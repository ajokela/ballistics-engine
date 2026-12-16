//! Altitude-dependent wind shear modeling for ballistics.
//!
//! Wind shear refers to the change in wind speed and/or direction with altitude.
//! This is important for long-range ballistics where projectiles reach significant
//! altitudes and experience different wind conditions at different heights.
//!
//! Boundary-layer profiles are keyed off height above the local ground.
//!
//! The models: `none`; `logarithmic` and `power_law`, which scale the wind entered at the 10 m
//! reference height to the height flown (floored at the entered wind on a trajectory);
//! `ekman_spiral`, the neutral two-layer boundary layer of [`EkmanBoundaryLayer`], which is
//! `logarithmic` in its surface layer and above it turns (veering north of the equator, backing
//! south of it) and speeds up toward the geostrophic wind, and needs the latitude; and
//! `custom_layers`, wind given by height ([`WindLayer`]), which replaces the entered wind
//! ([`wind_from_layers`]). Every trajectory solver applies all of them to the local wind (the
//! range segment's, or the entered wind), as a speed ratio and a turn about the vertical; the
//! vertical wind passes through. [`WindShearModel::from_name`] reads the names, and
//! [`validate_wind_shear_inputs`] says why inputs' shear cannot be flown, as every checked
//! solver does.
//!
//! The public helpers take a height relative to the muzzle. [`boundary_layer_speed_ratio`],
//! [`try_get_wind_at_position`], [`get_wind_at_position`] and
//! [`WindShearWindSock::vector_for_position`] add an assumed 1.5 m muzzle height to it.
//! [`try_get_wind_at_position`] is the wind the kernels fly at that height, every model
//! included.
//!
//! The trajectory kernels measure the height from their own frame instead. They integrate in
//! the shot frame, whose y is measured perpendicular to the line of sight from the level
//! `BallisticInputs::muzzle_height` is measured from, and their ground-impact check
//! (`ground_threshold`) compares that y too, so the ground they model runs parallel to the line
//! of sight. Boundary-layer shear uses the same ground: the height above it is y plus the height
//! of y = 0 above the ground, which is nothing when `muzzle_height` is set (y = 0 is then the
//! ground it was measured from) and the assumed 1.5 m when it is left at 0 (y = 0 is then the
//! bore). On an inclined shot that ground rises or falls with the line of sight, as it does
//! between a shooter and a target both standing on it, so the shooting angle does not enter.
//! Level ground at the shooter's elevation would instead read a bullet arriving at an uphill
//! target as hundreds of metres above the ground it is about to hit, and a downhill shot as
//! below the ground.

use nalgebra::{Complex, Vector3};

/// Bore height above the ground assumed when a frame's y = 0 is the bore and its real height
/// is unknown: the public relative-to-the-muzzle helpers, and a kernel whose `muzzle_height`
/// is left at 0.
const APPROX_MUZZLE_HEIGHT_AGL_M: f64 = 1.5;

/// Wind shear model types
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum WindShearModel {
    None,
    Logarithmic,
    PowerLaw,
    EkmanSpiral,
    CustomLayers,
}

/// Wind at one height: a custom layer (`custom_layers`), a profile's surface wind, or its
/// geostrophic wind. `altitude_m` is the height above the local ground; `direction_deg` is the
/// direction the wind comes FROM in the shot-relative convention every wind input uses
/// (0 = headwind, 90 = from the right).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WindLayer {
    pub altitude_m: f64,
    pub speed_mps: f64,
    pub direction_deg: f64, // Direction wind is coming FROM
}

impl WindLayer {
    /// Convert to wind vector [x, y, z] in m/s
    /// STANDARD BALLISTICS CONVENTION: X=downrange, Y=vertical, Z=lateral
    pub fn to_vector(&self) -> Vector3<f64> {
        let ang = self.direction_deg.to_radians();
        crate::wind::wind_vector(self.speed_mps, ang, 0.0)
    }
}

/// Complete wind shear profile definition
#[derive(Debug, Clone)]
pub struct WindShearProfile {
    pub model: WindShearModel,
    pub surface_wind: WindLayer,
    pub reference_height: f64, // Standard meteorological measurement height
    pub roughness_length: f64, // Surface roughness (0.03 = short grass)
    pub power_exponent: f64,   // Power law exponent (1/7 for neutral stability)
    /// `EkmanSpiral` only: an explicit top of the boundary layer, overriding the geostrophic
    /// drag law. Its `speed_mps` is the geostrophic speed G, its `direction_deg` the direction
    /// G comes from (the turn from `surface_wind`'s direction is the cross-isobaric angle, a
    /// positive, clockwise turn veering as in the Northern Hemisphere), and its `altitude_m` the
    /// boundary-layer depth h. The surface layer still ends at 0.1 h and is still this
    /// profile's logarithmic one, and the Ekman layer between is the same matched spiral
    /// ([`EkmanBoundaryLayer`]), so `latitude_deg` is not needed with it.
    pub geostrophic_wind: Option<WindLayer>,
    pub custom_layers: Vec<WindLayer>,
    /// `EkmanSpiral` only: the latitude in degrees (north positive), which sets the Coriolis
    /// parameter of the Ekman layer and so its depth, its geostrophic wind and which way it
    /// turns. Required unless `geostrophic_wind` is given (0.52.0).
    pub latitude_deg: Option<f64>,
}

impl Default for WindShearProfile {
    fn default() -> Self {
        Self {
            model: WindShearModel::None,
            surface_wind: WindLayer {
                altitude_m: 0.0,
                speed_mps: 0.0,
                direction_deg: 0.0,
            },
            reference_height: 10.0,
            roughness_length: 0.03,
            power_exponent: 1.0 / 7.0,
            geostrophic_wind: None,
            custom_layers: Vec::new(),
            latitude_deg: None,
        }
    }
}

impl WindShearProfile {
    /// The wind at `altitude_m` above the ground, or why this profile cannot give it: an
    /// `EkmanSpiral` profile without a usable latitude or geostrophic wind, or a
    /// `CustomLayers` profile without valid layers ([`validate_wind_layers`]).
    ///
    /// `EkmanSpiral` is the crate's one Ekman model, [`EkmanBoundaryLayer`], driven by
    /// `surface_wind` as the wind at `reference_height` and with this profile's
    /// `roughness_length`; its surface layer is this profile's logarithmic profile.
    /// `CustomLayers` interpolates the layers, sorted by height, linearly in vector components
    /// and holds the end layers beyond them.
    pub fn try_wind_at_altitude(&self, altitude_m: f64) -> Result<Vector3<f64>, WindShearError> {
        match self.model {
            WindShearModel::EkmanSpiral => {
                let layer = self.ekman_layer()?;
                Ok(self.ekman_wind(&layer, altitude_m))
            }
            WindShearModel::CustomLayers => {
                if self.custom_layers.is_empty() {
                    return Err(WindShearError::MissingLayers);
                }
                let layers = validate_wind_layers(&self.custom_layers)?;
                Ok(wind_from_layers(&layers, altitude_m))
            }
            _ => Ok(self.get_wind_at_altitude(altitude_m)),
        }
    }

    /// Get wind vector at specified altitude.
    ///
    /// The unchecked form of [`WindShearProfile::try_wind_at_altitude`]. Where that refuses:
    /// an `EkmanSpiral` profile with no usable latitude or geostrophic wind gives this
    /// profile's logarithmic profile, which is the Ekman model's surface layer carried to every
    /// height (no turning); a `CustomLayers` profile with no layers gives `surface_wind`; layers
    /// out of order are interpolated in height order.
    pub fn get_wind_at_altitude(&self, altitude_m: f64) -> Vector3<f64> {
        match self.model {
            WindShearModel::None => self.surface_wind.to_vector(),
            WindShearModel::Logarithmic => self.logarithmic_profile(altitude_m),
            WindShearModel::PowerLaw => self.power_law_profile(altitude_m),
            WindShearModel::EkmanSpiral => match self.ekman_layer() {
                Ok(layer) => self.ekman_wind(&layer, altitude_m),
                Err(_) => self.logarithmic_profile(altitude_m),
            },
            WindShearModel::CustomLayers => self.interpolate_layers(altitude_m),
        }
    }

    /// This profile's Ekman boundary layer: from `geostrophic_wind` when given, otherwise
    /// from the drag law at `latitude_deg`.
    fn ekman_layer(&self) -> Result<EkmanBoundaryLayer, WindShearError> {
        let u10 = self.surface_wind.speed_mps;
        if !u10.is_finite() || u10 < 0.0 {
            return Err(WindShearError::InvalidSurfaceWind);
        }
        match self.geostrophic_wind {
            Some(top) => EkmanBoundaryLayer::from_geostrophic_wind(
                u10,
                self.surface_wind.direction_deg,
                top,
                self.roughness_length,
                self.reference_height,
            ),
            None => EkmanBoundaryLayer::with_surface(
                u10,
                self.latitude_deg.ok_or(WindShearError::MissingLatitude)?,
                self.roughness_length,
                self.reference_height,
            ),
        }
    }

    /// The Ekman model's wind at `altitude_m`: this profile's logarithmic profile itself up to
    /// the surface-layer top, and above it the surface wind turned by the veer and scaled by
    /// the ratio.
    fn ekman_wind(&self, layer: &EkmanBoundaryLayer, altitude_m: f64) -> Vector3<f64> {
        if altitude_m <= layer.surface_layer_top_m() {
            return self.logarithmic_profile(altitude_m);
        }
        let (z0, z_ref) = (self.roughness_length, self.reference_height);
        let (ratio, veer) = layer.ratio_and_veer_with(altitude_m, |z| {
            if z0 > 0.0 && z_ref > z0 && z > z0 {
                (z / z0).ln() / (z_ref / z0).ln()
            } else {
                1.0
            }
        });
        rotate_horizontal(self.surface_wind.to_vector(), ratio, veer)
    }

    /// Logarithmic wind profile (boundary layer)
    /// U(z) = U_ref * ln(z/z0) / ln(z_ref/z0)
    fn logarithmic_profile(&self, altitude_m: f64) -> Vector3<f64> {
        self.surface_wind.to_vector() * self.logarithmic_ratio(altitude_m)
    }

    /// The logarithmic profile's speed ratio U(z) / U_ref at `altitude_m` above the ground:
    /// a property of the profile's shape alone, whatever `surface_wind` is.
    fn logarithmic_ratio(&self, altitude_m: f64) -> f64 {
        // Handle negative altitudes (bullet below sight line)
        // Use absolute altitude, but add small offset only if very close to ground
        let effective_altitude = if altitude_m < 0.0 {
            // For negative altitudes, use a small positive value
            0.001 // 1mm above ground
        } else if altitude_m < 0.001 {
            // Very small positive altitudes
            0.001
        } else {
            altitude_m
        };

        // If very close to roughness length, return near-zero wind
        if effective_altitude <= self.roughness_length {
            return 0.0;
        }

        // Calculate speed ratio
        let speed_ratio = if effective_altitude > self.roughness_length
            && self.reference_height > self.roughness_length
        {
            (effective_altitude / self.roughness_length).ln()
                / (self.reference_height / self.roughness_length).ln()
        } else {
            1.0
        };
        speed_ratio.max(0.0)
    }

    /// Power law wind profile
    fn power_law_profile(&self, altitude_m: f64) -> Vector3<f64> {
        self.surface_wind.to_vector() * self.power_law_ratio(altitude_m)
    }

    /// The power-law profile's speed ratio (z / z_ref)^p at `altitude_m` above the ground,
    /// whatever `surface_wind` is.
    fn power_law_ratio(&self, altitude_m: f64) -> f64 {
        if altitude_m <= 0.0 {
            return 0.0;
        }
        (altitude_m / self.reference_height).powf(self.power_exponent)
    }

    /// Interpolate wind from custom altitude layers: [`wind_from_layers`] on the layers in
    /// height order (sorted here when they are not), and `surface_wind` when there are none.
    fn interpolate_layers(&self, altitude_m: f64) -> Vector3<f64> {
        if self.custom_layers.is_empty() {
            return self.surface_wind.to_vector();
        }
        if self
            .custom_layers
            .windows(2)
            .all(|pair| pair[0].altitude_m <= pair[1].altitude_m)
        {
            return wind_from_layers(&self.custom_layers, altitude_m);
        }
        let mut sorted = self.custom_layers.clone();
        sorted.sort_by(|a, b| a.altitude_m.total_cmp(&b.altitude_m));
        wind_from_layers(&sorted, altitude_m)
    }
}

/// Extended wind sock with altitude-dependent shear
#[derive(Debug, Clone)]
pub struct WindShearWindSock {
    pub segments: Vec<(f64, f64, f64)>, // (speed_mps, angle_deg, until_range_m)
    pub shear_profile: Option<WindShearProfile>,
    /// Site elevation above sea level, retained as metadata for API compatibility. Boundary-layer
    /// profiles use height above local ground and must not add this value.
    pub shooter_altitude_m: f64,
}

impl WindShearWindSock {
    pub fn new(segments: Vec<(f64, f64, f64)>, shear_profile: Option<WindShearProfile>) -> Self {
        Self {
            segments,
            shear_profile,
            shooter_altitude_m: 0.0,
        }
    }

    pub fn with_shooter_altitude(
        segments: Vec<(f64, f64, f64)>,
        shear_profile: Option<WindShearProfile>,
        shooter_altitude_m: f64,
    ) -> Self {
        Self {
            segments,
            shear_profile,
            shooter_altitude_m,
        }
    }

    /// Get wind vector for 3D position
    /// Standard ballistics coordinate system: X=downrange, Y=vertical, Z=lateral
    ///
    /// `position.y` is the height relative to the muzzle; every profile adds the assumed 1.5 m
    /// muzzle height to it. The range segment's wind is the operative wind (the profile's
    /// `surface_wind` when the segment is calm). A logarithmic or power-law profile scales it
    /// by the profile's speed ratio, which its shape sets (the surface wind's speed does not
    /// enter), floored at 1. An Ekman profile turns and scales it as
    /// [`EkmanBoundaryLayer`] does for that wind and the profile's latitude (or geostrophic
    /// wind), its surface layer being the floored logarithmic profile; without a usable
    /// latitude it is that logarithmic profile alone, unturned. A custom-layer profile replaces
    /// the horizontal wind with its layers ([`wind_from_layers`]), or leaves the segment's
    /// wind when it has none.
    pub fn vector_for_position(&self, position: Vector3<f64>) -> Vector3<f64> {
        let range_m = position.x; // X is downrange (McCoy)
        let altitude_m = position.y; // Relative to shooter

        // Get base wind at this range
        let base_wind = self.get_range_wind(range_m);

        let Some(profile) = &self.shear_profile else {
            return base_wind;
        };
        let operative_wind = || {
            if base_wind.norm() > 0.0 {
                base_wind
            } else {
                profile.surface_wind.to_vector()
            }
        };
        match profile.model {
            WindShearModel::None => base_wind,
            WindShearModel::Logarithmic | WindShearModel::PowerLaw => {
                // McCoy Y is height relative to launch, not height above ground. Apply the
                // same approximate muzzle-height offset and operative-wind floor as the
                // high-level shear API. Site elevation above sea level is intentionally not
                // part of this boundary-layer height (MBA-1165, MBA-1166).
                let speed_ratio = profile_boundary_layer_speed_ratio(profile, altitude_m);
                operative_wind() * speed_ratio
            }
            WindShearModel::EkmanSpiral => {
                let operative = operative_wind();
                let height_agl_m = profile_height_agl_m(profile, altitude_m);
                let floored_log = |z: f64| profile_boundary_layer_speed_ratio_agl(profile, z);
                let u10 = operative.x.hypot(operative.z);
                let layer = match profile.geostrophic_wind {
                    Some(top) => EkmanBoundaryLayer::from_geostrophic_wind(
                        u10,
                        profile.surface_wind.direction_deg,
                        top,
                        profile.roughness_length,
                        profile.reference_height,
                    ),
                    None => profile
                        .latitude_deg
                        .ok_or(WindShearError::MissingLatitude)
                        .and_then(|latitude| {
                            EkmanBoundaryLayer::with_surface(
                                u10,
                                latitude,
                                profile.roughness_length,
                                profile.reference_height,
                            )
                        }),
                };
                match layer {
                    Ok(layer) => {
                        let (ratio, veer) = layer.ratio_and_veer_with(height_agl_m, floored_log);
                        rotate_horizontal(operative, ratio, veer)
                    }
                    Err(_) => operative * floored_log(height_agl_m),
                }
            }
            WindShearModel::CustomLayers => {
                if profile.custom_layers.is_empty() {
                    return base_wind;
                }
                let layered = profile.interpolate_layers(profile_height_agl_m(profile, altitude_m));
                Vector3::new(layered.x, base_wind.y, layered.z)
            }
        }
    }

    /// Get wind based on horizontal range
    /// Returns wind vector in standard ballistics coordinates: X=downrange, Y=vertical, Z=lateral
    fn get_range_wind(&self, range_m: f64) -> Vector3<f64> {
        if range_m.is_nan() || self.segments.is_empty() {
            return Vector3::zeros();
        }

        // Find appropriate wind segment
        for &(speed_mps, angle_deg, until_dist) in &self.segments {
            if range_m <= until_dist {
                let ang = angle_deg.to_radians();
                return crate::wind::wind_vector(speed_mps, ang, 0.0);
            }
        }

        // Beyond all segments
        Vector3::zeros()
    }
}

/// A logarithmic or power-law profile's speed ratio at a height relative to the muzzle, floored
/// at 1 (the operative wind). The ratio is the profile's shape, its `surface_wind` aside: the
/// sock scales the range segment's wind by it, so a profile given no surface wind scales that
/// wind as one given any.
fn profile_boundary_layer_speed_ratio(profile: &WindShearProfile, height_rel_launch_m: f64) -> f64 {
    let height_agl_m = profile_height_agl_m(profile, height_rel_launch_m);
    let ratio = match profile.model {
        WindShearModel::Logarithmic => profile.logarithmic_ratio(height_agl_m),
        WindShearModel::PowerLaw => profile.power_law_ratio(height_agl_m),
        _ => 1.0,
    };
    ratio.max(1.0)
}

/// The sock's height above the ground for a height relative to the muzzle: the assumed muzzle
/// height added, and kept just above the profile's roughness length.
fn profile_height_agl_m(profile: &WindShearProfile, height_rel_launch_m: f64) -> f64 {
    let minimum_height_m = profile.roughness_length.max(0.0) * 1.000_1;
    (height_rel_launch_m + APPROX_MUZZLE_HEIGHT_AGL_M).max(minimum_height_m)
}

/// The profile's logarithmic speed ratio at a height above the ground, floored at 1 (the
/// operative wind), as the sock flies it: the surface layer of its Ekman model.
fn profile_boundary_layer_speed_ratio_agl(profile: &WindShearProfile, height_agl_m: f64) -> f64 {
    let minimum_height_m = profile.roughness_length.max(0.0) * 1.000_1;
    let z0 = profile.roughness_length;
    let z_ref = profile.reference_height;
    if !(z0 > 0.0 && z_ref > z0) {
        return 1.0;
    }
    ((height_agl_m.max(minimum_height_m) / z0).ln() / (z_ref / z0).ln()).max(1.0)
}

/// Boundary-layer wind-speed multiplier for a projectile flying `height_rel_launch_m` above the
/// muzzle (McCoy Y / height relative to the line of departure).
///
/// The user-supplied wind is treated as the *operative* surface/flight wind: the multiplier is
/// floored at 1.0 so the wind is never reduced below the input value, and only increases
/// (logarithmically, or by the 1/7 power law) for trajectories that climb well above the standard
/// 10 m meteorological reference height. This matches the uniform-wind convention used by standard
/// ballistic solvers for flat fire, while still adding genuine shear for high-angle / ELR shots.
///
/// Height above ground is approximated as the bullet's height gained plus an assumed muzzle
/// height. Shooter altitude above *sea level* is deliberately excluded: boundary-layer shear is
/// relative to the local ground, and air-density effects of altitude are modelled separately.
///
/// This replaces the previous behaviour where the height-relative-to-line-of-sight (~0 for flat
/// fire) was treated as a true above-ground altitude and clamped to zero below the roughness
/// length, which zeroed the crosswind for almost the whole flight (~5x too little drift).
///
/// The trajectory kernels do not call this: they know where their y = 0 is and use the
/// height above ground directly (see the module docs).
///
/// Only `Logarithmic` and `PowerLaw` are speed ratios alone; every other model gives 1.0. The
/// Ekman spiral turns the wind as well as scaling it, above a surface layer whose ratio is
/// `Logarithmic`'s ([`EkmanBoundaryLayer`]), and custom layers replace the wind.
pub fn boundary_layer_speed_ratio(height_rel_launch_m: f64, model: WindShearModel) -> f64 {
    boundary_layer_speed_ratio_agl(height_rel_launch_m + APPROX_MUZZLE_HEIGHT_AGL_M, model)
}

/// Height above the ground of a trajectory frame's y = 0: nothing when `muzzle_height_m` is
/// set (y = 0 is the ground it was measured from), the assumed bore height when it is left at
/// 0 (y = 0 is the bore, whose real height is unknown).
///
/// A nonzero `muzzle_height_m` of either sign states the frame's datum, so only exactly 0 is
/// read as unset; `BallisticInputs::default()` leaves it there.
pub(crate) fn frame_datum_height_agl_m(muzzle_height_m: f64) -> f64 {
    if muzzle_height_m == 0.0 {
        APPROX_MUZZLE_HEIGHT_AGL_M
    } else {
        0.0
    }
}

/// Boundary-layer shear height above the ground of a point whose shot-frame y is `y_m` in a
/// trajectory kernel: y, measured perpendicular to the line of sight, plus the height of y = 0
/// above the ground ([`frame_datum_height_agl_m`]).
///
/// The kernels' ground runs parallel to the line of sight, the plane their `ground_threshold`
/// check already uses, so neither the downrange distance nor the shooting angle enters (see the
/// module docs). On a level shot y is the world height.
pub(crate) fn shear_height_agl_m(y_m: f64, muzzle_height_m: f64) -> f64 {
    y_m + frame_datum_height_agl_m(muzzle_height_m)
}

/// [`boundary_layer_speed_ratio`] for a height already measured above the ground, as the
/// trajectory kernels compute it with [`shear_height_agl_m`]. Same profile, same floor at 1.0.
pub(crate) fn boundary_layer_speed_ratio_agl(height_agl_m: f64, model: WindShearModel) -> f64 {
    const Z0: f64 = 0.03; // surface roughness length (short grass)
    const H_REF: f64 = 10.0; // standard meteorological reference height of the input wind

    let height_agl = height_agl_m.max(Z0 * 1.000_1);
    let ratio = match model {
        WindShearModel::PowerLaw => (height_agl / H_REF).powf(1.0 / 7.0),
        WindShearModel::Logarithmic => (height_agl / Z0).ln() / (H_REF / Z0).ln(),
        // Ekman turns as well as scales (KernelShear), custom layers replace the wind, and none
        // is none: no ratio of theirs is a speed ratio alone.
        _ => 1.0,
    };
    ratio.max(1.0)
}

/// The canonical wind shear model names every surface takes, in the order its messages list
/// them.
pub const WIND_SHEAR_MODEL_NAMES: [&str; 5] = [
    "none",
    "logarithmic",
    "power_law",
    "ekman_spiral",
    "custom_layers",
];

impl WindShearModel {
    /// The model a name selects, read in any letter case: the canonical names
    /// ([`WIND_SHEAR_MODEL_NAMES`]) and the CLI's aliases (`power-law`, `powerlaw` and
    /// `exponential` for `power_law`; `ekman-spiral` and `ekman` for `ekman_spiral`;
    /// `custom-layers` and `custom` for `custom_layers`). `None` for any other name: every
    /// solver that can refuse refuses it ([`WindShearError::UnknownModel`]).
    pub fn from_name(name: &str) -> Option<WindShearModel> {
        match name.to_ascii_lowercase().as_str() {
            "none" => Some(WindShearModel::None),
            "logarithmic" => Some(WindShearModel::Logarithmic),
            "power_law" | "power-law" | "powerlaw" | "exponential" => {
                Some(WindShearModel::PowerLaw)
            }
            "ekman_spiral" | "ekman-spiral" | "ekman" => Some(WindShearModel::EkmanSpiral),
            "custom_layers" | "custom-layers" | "custom" => Some(WindShearModel::CustomLayers),
            _ => None,
        }
    }

    /// The model's canonical name.
    pub fn canonical_name(self) -> &'static str {
        match self {
            WindShearModel::None => "none",
            WindShearModel::Logarithmic => "logarithmic",
            WindShearModel::PowerLaw => "power_law",
            WindShearModel::EkmanSpiral => "ekman_spiral",
            WindShearModel::CustomLayers => "custom_layers",
        }
    }
}

/// Why a wind shear model cannot be flown as asked: the input it needs is missing or invalid.
/// Each message names the input to supply. The front ends word the same refusals in their own
/// inputs' names (the CLI's flags, solve-json's paths).
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum WindShearError {
    /// A model name no solver knows.
    #[error(
        "unknown wind shear model '{0}': the models are none, logarithmic, power_law, \
         ekman_spiral and custom_layers"
    )]
    UnknownModel(String),
    /// `ekman_spiral` without a latitude.
    #[error(
        "wind shear model ekman_spiral needs the latitude: the Ekman layer's depth, its \
         geostrophic wind and which way it turns all follow from the Coriolis parameter \
         f = 2 Omega sin(latitude); set latitude"
    )]
    MissingLatitude,
    /// A latitude that is not a finite number from -90 to 90 degrees.
    #[error("latitude {0} is not a latitude: it must be a finite number from -90 to 90 degrees")]
    InvalidLatitude(f64),
    /// `ekman_spiral` within 5 degrees of the equator.
    #[error(
        "wind shear model ekman_spiral needs a latitude at least 5 degrees from the equator, \
         not {0} degrees: near the equator the Coriolis force vanishes and the geostrophic balance the \
         Ekman layer rests on does not hold"
    )]
    LatitudeNearEquator(f64),
    /// An Ekman profile whose surface wind speed is not a finite number at or above zero.
    #[error("the surface wind speed must be a finite number at or above 0 m/s")]
    InvalidSurfaceWind,
    /// An Ekman profile's explicit geostrophic wind with a speed, direction or height (the
    /// boundary-layer depth) that cannot be flown.
    #[error(
        "the geostrophic wind needs a finite speed at or above 0 m/s, a finite direction and a \
         finite height above 0 m (the boundary-layer depth)"
    )]
    InvalidGeostrophicWind,
    /// `custom_layers` without layers.
    #[error("wind shear model custom_layers needs at least one wind layer; set wind_layers")]
    MissingLayers,
    /// Layers given with shear off or with another model.
    #[error(
        "wind layers are given but the wind shear model is not custom_layers: enable wind \
         shear with custom_layers, or leave the layers out"
    )]
    LayersWithoutModel,
    /// A layer with a field that cannot be flown. `index` counts from 0 in the caller's order.
    #[error("wind layer {index}: {field} must be {requirement}")]
    InvalidLayer {
        index: usize,
        field: &'static str,
        requirement: &'static str,
    },
    /// Two layers at the same height. Indices count from 0 in the caller's order.
    #[error("wind layers {first} and {second} are both at {height_m} m: each height can carry one layer")]
    DuplicateLayerHeight {
        first: usize,
        second: usize,
        height_m: f64,
    },
    /// Custom layers given with an entered wind or range segments: the layers are the wind.
    #[error(
        "custom wind layers are the wind: give the layers or an entered wind (a wind speed or \
         range wind segments), not both"
    )]
    LayersWithEnteredWind,
}

/// The von Karman constant.
const VON_KARMAN: f64 = 0.4;
/// The Earth's rotation rate, rad/s.
const EARTH_ROTATION_RAD_PER_S: f64 = 7.292_115_9e-5;
/// The neutral geostrophic drag law's A (Hess & Garratt 2002a, as recommended there).
const GEOSTROPHIC_DRAG_A: f64 = 1.3;
/// The neutral geostrophic drag law's B (Hess & Garratt 2002a, as recommended there).
const GEOSTROPHIC_DRAG_B: f64 = 4.4;
/// The neutral boundary-layer depth over land in units of u*/|f| (Hess 2004).
const NEUTRAL_DEPTH_COEFFICIENT: f64 = 0.35;
/// The surface layer's share of the boundary layer (Stull 1988).
const SURFACE_LAYER_FRACTION: f64 = 0.1;
/// The least |latitude| the Ekman model flies, degrees.
const EKMAN_MIN_LATITUDE_DEG: f64 = 5.0;
/// The `logarithmic` model's roughness length and reference height, m: the kernels' surface
/// layer, so their Ekman model's too.
const KERNEL_Z0_M: f64 = 0.03;
const KERNEL_Z_REF_M: f64 = 10.0;

/// The neutral friction velocity for a wind `u10_mps` at `z_ref` over roughness `z0`, from the
/// log law; 0 for a surface with no log law (z0 <= 0 or z_ref <= z0).
fn friction_velocity_mps(u10_mps: f64, z0: f64, z_ref: f64) -> f64 {
    if z0 > 0.0 && z_ref > z0 {
        VON_KARMAN * u10_mps / (z_ref / z0).ln()
    } else {
        0.0
    }
}

/// The Coriolis parameter at `latitude_deg`, 1/s.
fn coriolis_parameter(latitude_deg: f64) -> f64 {
    2.0 * EARTH_ROTATION_RAD_PER_S * latitude_deg.to_radians().sin()
}

/// The neutral boundary-layer depth `c u* / |f|`, m.
fn neutral_depth_m(u_star: f64, f: f64) -> f64 {
    NEUTRAL_DEPTH_COEFFICIENT * u_star / f.abs()
}

/// A latitude the Ekman model can fly, in degrees, or why not.
pub fn check_ekman_latitude(latitude_deg: f64) -> Result<f64, WindShearError> {
    if !latitude_deg.is_finite() || latitude_deg.abs() > 90.0 {
        return Err(WindShearError::InvalidLatitude(latitude_deg));
    }
    if latitude_deg.abs() < EKMAN_MIN_LATITUDE_DEG {
        return Err(WindShearError::LatitudeNearEquator(latitude_deg));
    }
    Ok(latitude_deg)
}

/// The neutral two-layer atmospheric boundary layer behind the `ekman_spiral` shear model: a
/// logarithmic surface layer under a modified Ekman layer, the textbook neutral boundary layer
/// (Holton & Hakim, *An Introduction to Dynamic Meteorology*, chapter 8, the Ekman layer and the
/// modified Ekman layer; Garratt 1992, *The Atmospheric Boundary Layer*, chapter 3, Rossby-number
/// similarity; Stull 1988, *An Introduction to Boundary Layer Meteorology*, chapter 1).
///
/// It is built from the wind entered at the reference height z_ref, U10 (on a trajectory, each
/// range segment's own wind), the roughness length z0 and the latitude phi:
///
/// * friction velocity, from the neutral log law: `u* = kappa U10 / ln(z_ref / z0)`, with
///   `kappa = 0.4`;
/// * Coriolis parameter `f = 2 Omega sin(phi)`, `Omega = 7.2921159e-5 rad/s`;
/// * geostrophic speed G and cross-isobaric angle alpha0 from the neutral geostrophic drag law
///   (Rossby-number similarity): with `m = ln(u* / (|f| z0)) - A`,
///   `G cos(alpha0) = (u* / kappa) m` and `G sin(alpha0) = (u* / kappa) B`, so
///   `G = (u* / kappa) sqrt(m^2 + B^2)` and `alpha0 = atan2(B, m)`, with `A = 1.3` and
///   `B = 4.4`, the neutral values Hess and Garratt (2002a, Boundary-Layer Meteorol. 104,
///   333-358) recommend;
/// * boundary-layer depth `h = c u* / |f|` with `c = 0.35`, the observed neutral depth over
///   land (Hess 2004, Boundary-Layer Meteorol. 110, 319-355), and the surface-layer top
///   `h_s = 0.1 h`.
///
/// The wind at a height z above the ground, as a complex number W in units of U10 whose real
/// axis is the entered wind's direction and whose imaginary axis is 90 degrees counterclockwise
/// from it, seen from above:
///
/// * `z <= h_s`: `W = S(z)`, the surface's logarithmic speed ratio, with no turning. On a
///   trajectory S is the `logarithmic` model's ratio, `ln(z / z0) / ln(z_ref / z0)` floored at 1
///   (the entered wind), so below `h_s` this model IS `logarithmic`, bit for bit.
/// * `h_s < z < h`: the constant-eddy-viscosity Ekman equation `K W'' = i f (W - W_g)`, solved
///   between the surface layer and the geostrophic wind for the two end conditions
///   `W(h_s) = S(h_s)` and `W(h) = W_g`:
///   `W(z) = W_g + (S(h_s) - W_g) sinh(lambda (h - z)) / sinh(lambda (h - h_s))`,
///   `lambda = (1 + i sgn(f)) gamma`, `gamma = pi / (h - h_s)`,
///   `W_g = (G / U10) exp(-i sgn(f) alpha0)`. The choice of gamma makes the Ekman depth
///   `pi / gamma` (Holton and Hakim's `D_E = pi sqrt(2 K / |f|)`) span the Ekman layer, that is
///   `K = |f| (h - h_s)^2 / (2 pi^2)`.
/// * `z >= h`: `W = W_g`, the geostrophic wind.
///
/// The speed ratio is `|W|` and the veer, the wind's clockwise turn seen from above, is
/// `-arg(W)`: positive (the wind veers with height) in the Northern Hemisphere, negative (it
/// backs) in the Southern. W is continuous at `h_s` and at `h`; between them the spiral turns
/// the wind monotonically toward alpha0 and runs slightly faster than G (the Ekman layer's
/// low-level jet).
///
/// For 10 mph (4.4704 m/s) at 45 degrees north over the `logarithmic` surface: `u*` = 0.3078
/// m/s, `h` = 1045 m, `h_s` = 104.5 m, G = 8.55 m/s (1.91 U10) and alpha0 = 23.3 degrees.
/// h_s grows with the wind (about 23 s times U10 at 45 degrees); in a wind under about 0.5 m/s
/// it is below the 10 m reference height, and the spiral begins there.
///
/// [`WindShearProfile::geostrophic_wind`] can replace the drag law and the depth with an
/// explicit G, direction and h ([`EkmanBoundaryLayer::from_geostrophic_wind`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EkmanBoundaryLayer {
    reference_speed_mps: f64,
    friction_velocity_mps: f64,
    coriolis_parameter: f64,
    depth_m: f64,
    surface_layer_top_m: f64,
    geostrophic_speed_mps: f64,
    veer_at_top_rad: f64,
}

impl EkmanBoundaryLayer {
    /// The boundary layer for a wind of `reference_speed_mps` at 10 m over the `logarithmic`
    /// model's surface (z0 = 0.03 m), at `latitude_deg`: the one the trajectory solvers fly.
    pub fn new(reference_speed_mps: f64, latitude_deg: f64) -> Result<Self, WindShearError> {
        Self::with_surface(
            reference_speed_mps,
            latitude_deg,
            KERNEL_Z0_M,
            KERNEL_Z_REF_M,
        )
    }

    /// [`EkmanBoundaryLayer::new`] over a surface of roughness length `roughness_length_m`,
    /// with the wind given at `reference_height_m`.
    pub fn with_surface(
        reference_speed_mps: f64,
        latitude_deg: f64,
        roughness_length_m: f64,
        reference_height_m: f64,
    ) -> Result<Self, WindShearError> {
        let latitude_deg = check_ekman_latitude(latitude_deg)?;
        if !reference_speed_mps.is_finite() || reference_speed_mps < 0.0 {
            return Err(WindShearError::InvalidSurfaceWind);
        }
        let z0 = roughness_length_m;
        let f = coriolis_parameter(latitude_deg);
        let u_star = friction_velocity_mps(reference_speed_mps, z0, reference_height_m);
        if u_star <= 0.0 || !u_star.is_finite() {
            // Calm (or a surface with no log law): no boundary layer to turn anything.
            return Ok(Self {
                reference_speed_mps,
                friction_velocity_mps: 0.0,
                coriolis_parameter: f,
                depth_m: 0.0,
                surface_layer_top_m: 0.0,
                geostrophic_speed_mps: reference_speed_mps,
                veer_at_top_rad: 0.0,
            });
        }
        let depth_m = neutral_depth_m(u_star, f);
        let m = (u_star / (f.abs() * z0)).ln() - GEOSTROPHIC_DRAG_A;
        let geostrophic_speed_mps = u_star / VON_KARMAN * m.hypot(GEOSTROPHIC_DRAG_B);
        let alpha0 = GEOSTROPHIC_DRAG_B.atan2(m);
        Ok(Self {
            reference_speed_mps,
            friction_velocity_mps: u_star,
            coriolis_parameter: f,
            depth_m,
            surface_layer_top_m: SURFACE_LAYER_FRACTION * depth_m,
            geostrophic_speed_mps,
            veer_at_top_rad: f.signum() * alpha0,
        })
    }

    /// The boundary layer with an explicit top: `top.speed_mps` is G, the turn from
    /// `surface_direction_deg` to `top.direction_deg` (wrapped to +-180 degrees, clockwise
    /// positive) is the veer at the top, and `top.altitude_m` is the depth h. The surface
    /// layer still ends at 0.1 h, and the spiral turns the way the top does.
    pub fn from_geostrophic_wind(
        reference_speed_mps: f64,
        surface_direction_deg: f64,
        top: WindLayer,
        roughness_length_m: f64,
        reference_height_m: f64,
    ) -> Result<Self, WindShearError> {
        if !reference_speed_mps.is_finite() || reference_speed_mps < 0.0 {
            return Err(WindShearError::InvalidSurfaceWind);
        }
        if !top.speed_mps.is_finite()
            || top.speed_mps < 0.0
            || !top.direction_deg.is_finite()
            || !surface_direction_deg.is_finite()
            || !top.altitude_m.is_finite()
            || top.altitude_m <= 0.0
        {
            return Err(WindShearError::InvalidGeostrophicWind);
        }
        let turn_deg =
            (top.direction_deg - surface_direction_deg + 180.0).rem_euclid(360.0) - 180.0;
        Ok(Self {
            reference_speed_mps,
            friction_velocity_mps: friction_velocity_mps(
                reference_speed_mps,
                roughness_length_m,
                reference_height_m,
            ),
            coriolis_parameter: f64::NAN,
            depth_m: top.altitude_m,
            surface_layer_top_m: SURFACE_LAYER_FRACTION * top.altitude_m,
            geostrophic_speed_mps: top.speed_mps,
            veer_at_top_rad: turn_deg.to_radians(),
        })
    }

    /// The friction velocity u*, m/s.
    pub fn friction_velocity_mps(&self) -> f64 {
        self.friction_velocity_mps
    }

    /// The Coriolis parameter f, 1/s (NaN for a layer built from an explicit geostrophic wind).
    pub fn coriolis_parameter(&self) -> f64 {
        self.coriolis_parameter
    }

    /// The boundary-layer depth h, m.
    pub fn depth_m(&self) -> f64 {
        self.depth_m
    }

    /// The surface-layer top h_s, m.
    pub fn surface_layer_top_m(&self) -> f64 {
        self.surface_layer_top_m
    }

    /// The geostrophic speed G, m/s.
    pub fn geostrophic_speed_mps(&self) -> f64 {
        self.geostrophic_speed_mps
    }

    /// The wind's turn at the top of the boundary layer, radians, clockwise seen from above
    /// positive: the cross-isobaric angle alpha0, positive (veering) in the Northern
    /// Hemisphere and negative (backing) in the Southern.
    pub fn veer_at_top_rad(&self) -> f64 {
        self.veer_at_top_rad
    }

    /// The speed ratio to the entered wind and the veer (radians, clockwise positive) at
    /// `height_agl_m`, over the `logarithmic` model's surface layer (floored at the entered
    /// wind): what the trajectory solvers fly.
    pub fn ratio_and_veer(&self, height_agl_m: f64) -> (f64, f64) {
        self.ratio_and_veer_with(height_agl_m, |z| {
            boundary_layer_speed_ratio_agl(z, WindShearModel::Logarithmic)
        })
    }

    /// [`EkmanBoundaryLayer::ratio_and_veer`] over a surface layer whose speed ratio at a
    /// height is `surface_ratio`.
    pub(crate) fn ratio_and_veer_with(
        &self,
        height_agl_m: f64,
        surface_ratio: impl Fn(f64) -> f64,
    ) -> (f64, f64) {
        let h_s = self.surface_layer_top_m;
        let h = self.depth_m;
        let has_ekman_layer = h > h_s && self.reference_speed_mps > 0.0;
        if !has_ekman_layer || height_agl_m <= h_s {
            return (surface_ratio(height_agl_m), 0.0);
        }
        let g = self.geostrophic_speed_mps / self.reference_speed_mps;
        if height_agl_m >= h {
            return (g, self.veer_at_top_rad);
        }
        let turn_sign = if self.veer_at_top_rad < 0.0 {
            -1.0
        } else {
            1.0
        };
        let w_s = Complex::new(surface_ratio(h_s), 0.0);
        let w_g = Complex::from_polar(g, -self.veer_at_top_rad);
        let gamma = std::f64::consts::PI / (h - h_s);
        let lambda = Complex::new(gamma, turn_sign * gamma);
        let shape = (lambda * (h - height_agl_m)).sinh() / (lambda * (h - h_s)).sinh();
        let w = w_g + (w_s - w_g) * shape;
        (w.norm(), -w.arg())
    }
}

/// Parse a `"SPEED:ANGLE:HEIGHT"` wind layer, the CLI's and the browser terminal's
/// `--wind-layer`, spelled as `--wind-segment` is: SPEED in mph (`imperial`) or m/s, ANGLE the
/// direction the wind comes from in degrees or a colon-free clock position (`3oc`, `10h30`),
/// HEIGHT above the ground in feet (`imperial`) or metres. The second element is whether ANGLE
/// was a clock position, which compass-referenced wind refuses.
pub fn parse_wind_layer_str_detailed(s: &str, imperial: bool) -> Result<(WindLayer, bool), String> {
    let parts: Vec<&str> = s.split(':').collect();
    if parts.len() != 3 {
        return Err(format!(
            "invalid wind layer '{s}': expected SPEED:ANGLE:HEIGHT (three colon-separated \
             values: the speed, the direction it blows from, and the height above the ground)"
        ));
    }
    let num = |i: usize, name: &str| -> Result<f64, String> {
        parts[i].trim().parse::<f64>().map_err(|_| {
            format!(
                "invalid wind layer '{s}': {name} '{}' is not a number",
                parts[i]
            )
        })
    };
    let speed = num(0, "speed")?;
    let (angle, angle_was_clock) = match crate::wind::parse_wind_direction(parts[1]) {
        Ok(parsed) => (parsed.degrees, parsed.was_clock),
        Err(crate::wind::WindDirectionParseError::Unrecognized(_)) => {
            return Err(format!(
                "invalid wind layer '{s}': angle '{}' is not a number or a clock position like \
                 3oc or 10h30",
                parts[1]
            ))
        }
        Err(e) => return Err(format!("invalid wind layer '{s}': {e}")),
    };
    let height = num(2, "height")?;
    if !speed.is_finite() || !angle.is_finite() || !height.is_finite() {
        return Err(format!(
            "invalid wind layer '{s}': speed, angle and height must be finite numbers"
        ));
    }
    if speed < 0.0 {
        return Err(format!("invalid wind layer '{s}': speed must be >= 0"));
    }
    if height < 0.0 {
        return Err(format!(
            "invalid wind layer '{s}': height must be >= 0 (above the ground)"
        ));
    }
    let (speed_mps, height_m) = if imperial {
        (speed * 0.44704, height * 0.3048) // mph -> m/s, feet -> metres
    } else {
        (speed, height)
    };
    Ok((
        WindLayer {
            altitude_m: height_m,
            speed_mps,
            direction_deg: angle,
        },
        angle_was_clock,
    ))
}

/// The checked copy of `layers`, sorted by height: every height finite and at or above 0 m,
/// every speed finite and at or above 0 m/s, every direction finite, and no two layers at one
/// height. Layers given out of order are sorted, not refused.
pub fn validate_wind_layers(layers: &[WindLayer]) -> Result<Vec<WindLayer>, WindShearError> {
    for (index, layer) in layers.iter().enumerate() {
        let invalid = |field, requirement| WindShearError::InvalidLayer {
            index,
            field,
            requirement,
        };
        if !layer.altitude_m.is_finite() || layer.altitude_m < 0.0 {
            return Err(invalid("the height", "a finite number at or above 0 m"));
        }
        if !layer.speed_mps.is_finite() || layer.speed_mps < 0.0 {
            return Err(invalid("the speed", "a finite number at or above 0 m/s"));
        }
        if !layer.direction_deg.is_finite() {
            return Err(invalid("the direction", "a finite number of degrees"));
        }
    }
    let mut indexed: Vec<(usize, WindLayer)> = layers.iter().copied().enumerate().collect();
    indexed.sort_by(|a, b| a.1.altitude_m.total_cmp(&b.1.altitude_m));
    for pair in indexed.windows(2) {
        if pair[0].1.altitude_m == pair[1].1.altitude_m {
            let (first, second) = (pair[0].0.min(pair[1].0), pair[0].0.max(pair[1].0));
            return Err(WindShearError::DuplicateLayerHeight {
                first,
                second,
                height_m: pair[0].1.altitude_m,
            });
        }
    }
    Ok(indexed.into_iter().map(|(_, layer)| layer).collect())
}

/// The wind at `height_m` above the ground from `layers`, sorted by height: linear in the
/// vector components between the two layers around it, the lowest layer's wind below them and
/// the highest's above. Zero when there are no layers.
pub fn wind_from_layers(layers: &[WindLayer], height_m: f64) -> Vector3<f64> {
    let (Some(first), Some(last)) = (layers.first(), layers.last()) else {
        return Vector3::zeros();
    };
    if height_m <= first.altitude_m {
        return first.to_vector();
    }
    if height_m >= last.altitude_m {
        return last.to_vector();
    }
    let upper = layers
        .iter()
        .position(|layer| layer.altitude_m >= height_m)
        .unwrap_or(layers.len() - 1);
    let low = &layers[upper.saturating_sub(1)];
    let high = &layers[upper];
    // MBA-246: two layers at one height cannot divide by their zero span.
    let span = high.altitude_m - low.altitude_m;
    if span.abs() < 1e-9 {
        return low.to_vector();
    }
    let ratio = (height_m - low.altitude_m) / span;
    low.to_vector() * (1.0 - ratio) + high.to_vector() * ratio
}

/// The horizontal part of `wind` turned clockwise, seen from above, by `veer_rad` and scaled by
/// `ratio`; the vertical part passes through unscaled (MBA-728). In the level frame x is
/// downrange and z is to the right, so a clockwise turn takes x toward z.
pub(crate) fn rotate_horizontal(wind: Vector3<f64>, ratio: f64, veer_rad: f64) -> Vector3<f64> {
    let (sin, cos) = veer_rad.sin_cos();
    Vector3::new(
        (wind.x * cos - wind.z * sin) * ratio,
        wind.y,
        (wind.x * sin + wind.z * cos) * ratio,
    )
}

/// Wind shear as a trajectory kernel flies it, resolved once per flight from the inputs
/// ([`KernelShear::resolve`]) and applied to the local wind at each step
/// ([`KernelShear::apply`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum KernelShear {
    /// `logarithmic` or `power_law`: the wind scaled by the speed ratio, never turned.
    Scale(WindShearModel),
    /// `ekman_spiral` at this latitude, degrees: [`EkmanBoundaryLayer::new`] for each local
    /// wind's own speed, turned and scaled.
    Ekman { latitude_deg: f64 },
    /// `custom_layers`, checked and sorted: they replace the horizontal wind.
    Layers(Vec<WindLayer>),
}

impl KernelShear {
    /// The shear a flight applies, `None` for none, or why it cannot be flown. The model name
    /// is read only with shear enabled; layers are refused unless the model is
    /// `custom_layers`.
    pub(crate) fn resolve(
        enable_wind_shear: bool,
        model: &str,
        latitude_deg: Option<f64>,
        layers: &[WindLayer],
    ) -> Result<Option<KernelShear>, WindShearError> {
        if !enable_wind_shear {
            if !layers.is_empty() {
                return Err(WindShearError::LayersWithoutModel);
            }
            return Ok(None);
        }
        let parsed = WindShearModel::from_name(model)
            .ok_or_else(|| WindShearError::UnknownModel(model.to_string()))?;
        if !layers.is_empty() && parsed != WindShearModel::CustomLayers {
            return Err(WindShearError::LayersWithoutModel);
        }
        match parsed {
            WindShearModel::None => Ok(None),
            WindShearModel::Logarithmic | WindShearModel::PowerLaw => {
                Ok(Some(KernelShear::Scale(parsed)))
            }
            WindShearModel::EkmanSpiral => {
                let latitude_deg =
                    check_ekman_latitude(latitude_deg.ok_or(WindShearError::MissingLatitude)?)?;
                Ok(Some(KernelShear::Ekman { latitude_deg }))
            }
            WindShearModel::CustomLayers => {
                if layers.is_empty() {
                    return Err(WindShearError::MissingLayers);
                }
                Ok(Some(KernelShear::Layers(validate_wind_layers(layers)?)))
            }
        }
    }

    /// The wind at `height_agl_m` above the ground, from the local level-frame wind
    /// `base_wind` (the range segment's, or the entered wind).
    ///
    /// `Scale` is [`apply_boundary_layer_shear_agl`] exactly. `Ekman` takes the local wind's
    /// horizontal speed as U10 and, below that wind's surface-layer top, is the `logarithmic`
    /// scaling bit for bit; above it the wind is turned and scaled by
    /// [`EkmanBoundaryLayer::ratio_and_veer`]. `Layers` replaces the horizontal wind with
    /// [`wind_from_layers`] and keeps the vertical wind.
    pub(crate) fn apply(&self, base_wind: Vector3<f64>, height_agl_m: f64) -> Vector3<f64> {
        match self {
            KernelShear::Scale(model) => {
                apply_boundary_layer_shear_agl(base_wind, height_agl_m, *model)
            }
            KernelShear::Ekman { latitude_deg } => {
                let u10 = base_wind.x.hypot(base_wind.z);
                let flies_spiral = u10 > 0.0 && u10.is_finite();
                // Below h_s, the surface layer: the logarithmic scaling itself, without the
                // drag law's logarithms. h_s as EkmanBoundaryLayer::new computes it.
                let below_surface_layer_top = || {
                    let u_star = friction_velocity_mps(u10, KERNEL_Z0_M, KERNEL_Z_REF_M);
                    let f = coriolis_parameter(*latitude_deg);
                    height_agl_m <= SURFACE_LAYER_FRACTION * neutral_depth_m(u_star, f)
                };
                if !flies_spiral || below_surface_layer_top() {
                    return apply_boundary_layer_shear_agl(
                        base_wind,
                        height_agl_m,
                        WindShearModel::Logarithmic,
                    );
                }
                match EkmanBoundaryLayer::new(u10, *latitude_deg) {
                    Ok(layer) => {
                        let (ratio, veer) = layer.ratio_and_veer(height_agl_m);
                        rotate_horizontal(base_wind, ratio, veer)
                    }
                    Err(_) => apply_boundary_layer_shear_agl(
                        base_wind,
                        height_agl_m,
                        WindShearModel::Logarithmic,
                    ),
                }
            }
            KernelShear::Layers(layers) => {
                let layered = wind_from_layers(layers, height_agl_m);
                Vector3::new(layered.x, base_wind.y, layered.z)
            }
        }
    }
}

/// Whether `inputs` ask for wind shear a solver can fly, as every checked solver judges it:
/// the model name is known, `ekman_spiral` has a latitude at least 5 degrees from the equator,
/// `custom_layers` has valid layers and no entered wind (`wind_speed` 0), and layers come with
/// no other model. The model is read only with `enable_wind_shear` set.
///
/// The unchecked kernels (`fast_integrate`, `fast_integrate_with_segments`,
/// `integrate_trajectory`) cannot return this error: they fail the flight instead (see their
/// docs). A caller of theirs, a language binding among them, checks here first; range wind
/// segments passed to them beside custom layers are the caller's to refuse
/// ([`WindShearError::LayersWithEnteredWind`]).
pub fn validate_wind_shear_inputs(inputs: &crate::BallisticInputs) -> Result<(), WindShearError> {
    let shear = KernelShear::resolve(
        inputs.enable_wind_shear,
        &inputs.wind_shear_model,
        inputs.latitude,
        &inputs.wind_layers,
    )?;
    if matches!(shear, Some(KernelShear::Layers(_))) && inputs.wind_speed != 0.0 {
        return Err(WindShearError::LayersWithEnteredWind);
    }
    Ok(())
}

/// The scaling model a name selects for the speed-ratio helpers, unknown names as `None` (no
/// shear).
pub(crate) fn boundary_layer_model_from_name(model: &str) -> WindShearModel {
    WindShearModel::from_name(model).unwrap_or(WindShearModel::None)
}

/// [`apply_boundary_layer_shear_agl`] for a height relative to the muzzle, with the assumed
/// muzzle height added: the public [`get_wind_at_position`] reading.
pub(crate) fn apply_boundary_layer_shear(
    base_wind: Vector3<f64>,
    height_rel_launch_m: f64,
    model: WindShearModel,
) -> Vector3<f64> {
    apply_boundary_layer_shear_agl(
        base_wind,
        height_rel_launch_m + APPROX_MUZZLE_HEIGHT_AGL_M,
        model,
    )
}

/// Scale `base_wind`'s horizontal components by the boundary-layer multiplier at
/// `height_agl_m` above the ground. The fast-integrate and RK45 kernels call this with
/// [`shear_height_agl_m`].
pub(crate) fn apply_boundary_layer_shear_agl(
    base_wind: Vector3<f64>,
    height_agl_m: f64,
    model: WindShearModel,
) -> Vector3<f64> {
    // MBA-728 pass-through decision: boundary-layer shear scales HORIZONTAL wind only;
    // vertical wind (WindConditions::vertical_speed / WindSegment::vertical_mps, already
    // carried on `base_wind.y` by the caller) passes through unscaled. Save/restore Y
    // around the uniform scale rather than special-casing the multiply itself, since this
    // helper is shared by the fast-integrate and RK45 shear paths and get_wind_at_position.
    let vertical = base_wind.y;
    let mut sheared = base_wind * boundary_layer_speed_ratio_agl(height_agl_m, model);
    sheared.y = vertical;
    sheared
}

/// The wind a trajectory solver flies at `position`, or why it cannot fly the shear asked for:
/// the checked form of [`get_wind_at_position`], given the latitude `ekman_spiral` needs and the
/// layers `custom_layers` needs.
///
/// The wind is the range segment's (the first, in distance order, whose `until_m` lies beyond
/// `position[0]`; calm past them all) with the shear applied exactly as the trajectory kernels
/// apply it (`KernelShear`): `logarithmic` and `power_law` scale it, floored at the entered
/// wind; `ekman_spiral` turns and scales it as [`EkmanBoundaryLayer`] does for that wind's speed
/// at `latitude_deg`, its surface layer being `logarithmic`; `custom_layers` replaces its
/// horizontal part with [`wind_from_layers`]. The vertical wind passes through. The shear
/// height above the ground is `position[1]`, the height relative to the muzzle, plus the
/// assumed 1.5 m muzzle height, as for [`get_wind_at_position`].
///
/// # Errors
/// What [`validate_wind_shear_inputs`] refuses: an unknown model name, `ekman_spiral` without a
/// latitude at least 5 degrees from the equator, `custom_layers` without valid layers or beside
/// a segment with a nonzero speed ([`WindShearError::LayersWithEnteredWind`]), and layers with
/// another model. With `enable_wind_shear` off the model name is not read.
pub fn try_get_wind_at_position(
    position: &Vector3<f64>,
    wind_segments: &[crate::wind::WindSegment],
    enable_wind_shear: bool,
    wind_shear_model: &str,
    latitude_deg: Option<f64>,
    wind_layers: &[WindLayer],
) -> Result<Vector3<f64>, WindShearError> {
    let shear = KernelShear::resolve(
        enable_wind_shear,
        wind_shear_model,
        latitude_deg,
        wind_layers,
    )?;
    if matches!(shear, Some(KernelShear::Layers(_)))
        && wind_segments.iter().any(|segment| segment.speed_kmh != 0.0)
    {
        return Err(WindShearError::LayersWithEnteredWind);
    }
    let base_wind = segment_wind_at(position[0], wind_segments);
    Ok(match shear {
        Some(shear) => shear.apply(base_wind, position[1] + APPROX_MUZZLE_HEIGHT_AGL_M),
        None => base_wind,
    })
}

/// The range segment's wind at `range_m` as the trajectory kernels look it up: the segments in
/// distance order, the first whose `until_m` lies beyond `range_m`, calm past them all.
fn segment_wind_at(range_m: f64, wind_segments: &[crate::wind::WindSegment]) -> Vector3<f64> {
    let mut sorted = wind_segments.to_vec();
    crate::wind::sort_wind_segments_by_distance(&mut sorted);
    crate::trajectory_integration::wind_vector_for_range(range_m, &sorted)
}

/// High-level API function to get wind at arbitrary position
///
/// This is a convenience wrapper that handles wind segments, shear models,
/// and altitude calculations in a single function call.
///
/// The shear height is `position[1]` taken as the height relative to the muzzle on a level
/// shot, plus an assumed 1.5 m muzzle height. The trajectory kernels no longer call this: they
/// measure the height above the ground from their own frame (see the module docs).
///
/// This is the unchecked form of [`try_get_wind_at_position`], which takes the latitude and
/// layers and gives the wind the trajectory solvers fly for every model; prefer it. The segment
/// lookup and the `logarithmic` and `power_law` winds are the same.
///
/// # Arguments
/// * `position` - 3D position vector [x_downrange, y_vertical, z_lateral]
/// * `wind_segments` - Wind segments as [`crate::wind::WindSegment`] (speed_kmh, angle_deg, until_distance_m)
/// * `enable_wind_shear` - Whether to apply wind shear modeling
/// * `wind_shear_model` - Model name ([`WindShearModel::from_name`]). This function takes no
///   latitude and no layers: `ekman_spiral` gives its surface layer, the `logarithmic` profile,
///   at every height (the turn above 0.1 of the boundary-layer depth needs the latitude; use
///   [`try_get_wind_at_position`]), and `custom_layers` and an unknown name give the unsheared
///   wind.
/// * `shooter_altitude_m` - Shooter's altitude above sea level. Not read: boundary-layer shear
///   is keyed off the height above the local ground (kept for API stability).
///
/// # Returns
/// Wind vector in m/s [x_downrange, y_vertical, z_lateral]
pub fn get_wind_at_position(
    position: &Vector3<f64>,
    wind_segments: &[crate::wind::WindSegment],
    enable_wind_shear: bool,
    wind_shear_model: &str,
    shooter_altitude_m: f64,
) -> Vector3<f64> {
    let _ = shooter_altitude_m;
    let base_wind = segment_wind_at(position[0], wind_segments);
    if !enable_wind_shear {
        return base_wind;
    }
    let model = match boundary_layer_model_from_name(wind_shear_model) {
        // Without a latitude, the Ekman model's surface layer; see the docs.
        WindShearModel::EkmanSpiral => WindShearModel::Logarithmic,
        model => model,
    };
    // Custom layers (none given here), none, or an unknown name scale by 1 (unsheared);
    // apply_boundary_layer_shear preserves the vertical wind unscaled (MBA-728).
    apply_boundary_layer_shear(base_wind, position[1], model)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_wind_layer() {
        // Standard ballistics coordinate system: X=downrange, Y=vertical, Z=lateral
        // Wind direction: 0°=headwind, 90°=from right, 180°=tailwind, 270°=from left

        // Test 0° wind (from north/front - headwind)
        let layer_headwind = WindLayer {
            altitude_m: 100.0,
            speed_mps: 10.0,
            direction_deg: 0.0, // Wind from front (headwind)
        };

        let vec = layer_headwind.to_vector();
        assert!(
            (vec.x - (-10.0)).abs() < 1e-6,
            "0° wind should be headwind (negative X downrange)"
        );
        assert_eq!(vec.y, 0.0);
        assert!(
            (vec.z).abs() < 1e-6,
            "0° wind (headwind) should have zero lateral (Z) component"
        );

        // Test 90° wind (from right)
        let layer_crosswind = WindLayer {
            altitude_m: 100.0,
            speed_mps: 10.0,
            direction_deg: 90.0, // Wind from right
        };

        let vec_cross = layer_crosswind.to_vector();
        assert!(
            (vec_cross.z - (-10.0)).abs() < 1e-6,
            "90° wind should have negative Z lateral (from right)"
        );
        assert_eq!(vec_cross.y, 0.0);
        assert!(
            (vec_cross.x).abs() < 1e-6,
            "90° wind (crosswind) should have zero downrange (X) component"
        );
    }

    #[test]
    fn test_logarithmic_profile() {
        let profile = WindShearProfile {
            model: WindShearModel::Logarithmic,
            surface_wind: WindLayer {
                altitude_m: 0.0,
                speed_mps: 10.0,
                direction_deg: 0.0,
            },
            ..Default::default()
        };

        // Wind should increase with altitude
        let v10 = profile.get_wind_at_altitude(10.0).norm();
        let v50 = profile.get_wind_at_altitude(50.0).norm();
        let v100 = profile.get_wind_at_altitude(100.0).norm();

        assert!(v10 > 0.0);
        assert!(v50 > v10);
        assert!(v100 > v50);
    }

    #[test]
    fn test_boundary_layer_speed_ratio_flat_fire_full_wind() {
        // Flat-fire trajectory: bullet stays within a few metres of launch height (and drops
        // below the line of sight). The operative wind must NOT be attenuated -> ratio == 1.0.
        for &h in &[-15.0, -11.3, -1.0, -0.2, 0.0, 0.14, 1.5, 5.0, 8.0] {
            let r_log = boundary_layer_speed_ratio(h, WindShearModel::Logarithmic);
            let r_pow = boundary_layer_speed_ratio(h, WindShearModel::PowerLaw);
            assert!(
                (r_log - 1.0).abs() < 1e-9,
                "logarithmic ratio at h={h} should be 1.0 (full wind), got {r_log}"
            );
            assert!(
                (r_pow - 1.0).abs() < 1e-9,
                "power-law ratio at h={h} should be 1.0 (full wind), got {r_pow}"
            );
        }
    }

    #[test]
    fn test_boundary_layer_speed_ratio_increases_aloft() {
        // Well above the 10 m reference height the wind shears UP and is monotonic in altitude.
        let r100 = boundary_layer_speed_ratio(100.0, WindShearModel::Logarithmic);
        let r300 = boundary_layer_speed_ratio(300.0, WindShearModel::Logarithmic);
        assert!(r100 > 1.0, "ratio at 100 m should exceed 1.0, got {r100}");
        assert!(
            r300 > r100,
            "ratio should increase with altitude: {r300} !> {r100}"
        );
        // Magnitude sanity: ~1.4x at ~100 m above ground for the logarithmic profile.
        assert!(
            (r100 - 1.40).abs() < 0.10,
            "ratio at ~100 m should be ~1.4, got {r100}"
        );
    }

    #[test]
    fn test_power_law_profile() {
        let profile = WindShearProfile {
            model: WindShearModel::PowerLaw,
            surface_wind: WindLayer {
                altitude_m: 0.0,
                speed_mps: 10.0,
                direction_deg: 0.0,
            },
            ..Default::default()
        };

        // Check power law relationship
        let v100 = profile.get_wind_at_altitude(100.0).norm();
        let expected = 10.0 * (100.0_f64 / 10.0).powf(1.0 / 7.0);
        assert!((v100 - expected).abs() < 0.01);
    }

    /// 10 mph, the speed the CLI's examples use.
    const U10: f64 = 4.4704;

    fn kernel_ekman(latitude_deg: f64) -> KernelShear {
        KernelShear::resolve(true, "ekman_spiral", Some(latitude_deg), &[])
            .unwrap()
            .unwrap()
    }

    /// The layer's parameters are the neutral drag law's and the neutral depth's, computed
    /// here from their formulas: u* from the log law, f = 2 Omega sin(latitude),
    /// h = 0.35 u*/|f|, h_s = 0.1 h, and G and alpha0 from A = 1.3, B = 4.4. alpha0 is the
    /// observed 10-30 degree cross-isobaric angle, and G about twice the 10 m wind.
    #[test]
    fn ekman_layer_parameters_follow_the_neutral_drag_law() {
        for latitude_deg in [45.0, -45.0, 10.0, 70.0] {
            for u10 in [2.0, U10, 12.0] {
                let layer = EkmanBoundaryLayer::new(u10, latitude_deg).unwrap();
                let u_star = 0.4 * u10 / (10.0_f64 / 0.03).ln();
                let f = 2.0 * 7.292_115_9e-5 * latitude_deg.to_radians().sin();
                let h = 0.35 * u_star / f.abs();
                let m = (u_star / (f.abs() * 0.03)).ln() - 1.3;
                let g = u_star / 0.4 * (m * m + 4.4 * 4.4).sqrt();
                let alpha0 = 4.4_f64.atan2(m);
                let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs().max(1.0);
                assert!(close(layer.friction_velocity_mps(), u_star));
                assert!(close(layer.coriolis_parameter(), f));
                assert!(close(layer.depth_m(), h));
                assert!(close(layer.surface_layer_top_m(), 0.1 * h));
                assert!(close(layer.geostrophic_speed_mps(), g));
                assert!(close(layer.veer_at_top_rad(), f.signum() * alpha0));
                let alpha0_deg = alpha0.to_degrees();
                assert!(
                    (10.0..=30.0).contains(&alpha0_deg),
                    "alpha0 {alpha0_deg} deg at {latitude_deg} deg, {u10} m/s"
                );
                assert!((1.5..2.5).contains(&(g / u10)), "G/U10 {}", g / u10);
            }
        }
        // The documented example: 10 mph at 45 degrees north.
        let layer = EkmanBoundaryLayer::new(U10, 45.0).unwrap();
        assert!((layer.friction_velocity_mps() - 0.3078).abs() < 5e-5);
        assert!((layer.depth_m() - 1045.0).abs() < 0.5);
        assert!((layer.geostrophic_speed_mps() - 8.55).abs() < 0.005);
        assert!((layer.veer_at_top_rad().to_degrees() - 23.3).abs() < 0.05);
    }

    /// Up to the surface-layer top the Ekman model IS `logarithmic`, bit for bit, for any
    /// wind and either hemisphere: no turn, the same ratio, the vertical wind untouched.
    #[test]
    fn ekman_is_logarithmic_below_the_surface_layer_top_bit_for_bit() {
        for latitude_deg in [45.0, -45.0, 5.0, -89.0] {
            for (speed, direction_deg, vertical) in
                [(U10, 90.0, 0.0), (12.0, 33.0, 1.5), (0.5, 271.0, -2.0)]
            {
                let base =
                    crate::wind::wind_vector(speed, f64::to_radians(direction_deg), vertical);
                let h_s = EkmanBoundaryLayer::new(speed, latitude_deg)
                    .unwrap()
                    .surface_layer_top_m();
                let mut heights: Vec<f64> = (0..=200).map(|i| h_s * f64::from(i) / 200.0).collect();
                heights.extend([-3.0, 0.0, 1.5, 10.0].into_iter().filter(|z| *z <= h_s));
                for height in heights {
                    let ekman = kernel_ekman(latitude_deg).apply(base, height);
                    let log = KernelShear::Scale(WindShearModel::Logarithmic).apply(base, height);
                    for axis in 0..3 {
                        assert_eq!(
                            ekman[axis].to_bits(),
                            log[axis].to_bits(),
                            "{latitude_deg} deg, {speed} m/s from {direction_deg}, {height} m"
                        );
                    }
                }
            }
        }
        // A calm wind stays calm, at every height.
        let calm = Vector3::new(0.0, 0.7, 0.0);
        assert_eq!(kernel_ekman(45.0).apply(calm, 500.0), calm);
    }

    /// The spiral meets the surface layer at h_s and the geostrophic wind at h, without a
    /// jump, and holds G above h.
    #[test]
    fn ekman_is_continuous_at_the_surface_layer_top_and_the_top() {
        for latitude_deg in [45.0, -45.0, 20.0] {
            let layer = EkmanBoundaryLayer::new(U10, latitude_deg).unwrap();
            let (h_s, h) = (layer.surface_layer_top_m(), layer.depth_m());
            let wind = |z: f64| {
                let (ratio, veer) = layer.ratio_and_veer(z);
                Vector3::new(ratio * veer.cos(), 0.0, ratio * veer.sin())
            };
            let eps = 1e-6;
            assert!(
                (wind(h_s + eps) - wind(h_s)).norm() < 1e-6,
                "{latitude_deg}"
            );
            assert!((wind(h - eps) - wind(h)).norm() < 1e-6, "{latitude_deg}");
            assert_eq!(layer.ratio_and_veer(h_s).1, 0.0);
            let g = layer.geostrophic_speed_mps() / U10;
            for z in [h, h + 1.0, 3.0 * h] {
                assert_eq!(layer.ratio_and_veer(z), (g, layer.veer_at_top_rad()));
            }
        }
    }

    /// North of the equator the wind veers (turns clockwise) with height through the Ekman
    /// layer, south of it it backs, by the mirror-image angle, at the same speed; the turn
    /// grows steadily to alpha0 at the top.
    #[test]
    fn ekman_veers_north_and_backs_south() {
        let north = EkmanBoundaryLayer::new(U10, 45.0).unwrap();
        let south = EkmanBoundaryLayer::new(U10, -45.0).unwrap();
        let (h_s, h) = (north.surface_layer_top_m(), north.depth_m());
        let mut previous = 0.0;
        for i in 1..=100 {
            let z = h_s + (h - h_s) * f64::from(i) / 100.0;
            let (ratio_n, veer_n) = north.ratio_and_veer(z);
            let (ratio_s, veer_s) = south.ratio_and_veer(z);
            assert!(veer_n > 0.0 && veer_s < 0.0, "{z} m: {veer_n} {veer_s}");
            assert!((veer_n + veer_s).abs() < 1e-12, "{z} m");
            assert!((ratio_n - ratio_s).abs() < 1e-12, "{z} m");
            assert!(veer_n > previous, "{z} m: the turn must grow with height");
            previous = veer_n;
        }
        assert!((previous - north.veer_at_top_rad()).abs() < 1e-12);

        // Applied to a headwind (from 0 degrees, blowing toward the shooter), a veer brings
        // the wind round to come from the right, so its push turns to the left (-z).
        let headwind = crate::wind::wind_vector(U10, 0.0, 0.0);
        let aloft = 0.5 * (h_s + h);
        assert!(kernel_ekman(45.0).apply(headwind, aloft).z < 0.0);
        assert!(kernel_ekman(-45.0).apply(headwind, aloft).z > 0.0);
    }

    #[test]
    fn ekman_refuses_without_latitude_and_near_the_equator() {
        let resolve = |latitude| KernelShear::resolve(true, "ekman_spiral", latitude, &[]);
        assert_eq!(resolve(None), Err(WindShearError::MissingLatitude));
        for near in [0.0, 4.9, -4.9] {
            assert_eq!(
                resolve(Some(near)),
                Err(WindShearError::LatitudeNearEquator(near))
            );
            assert_eq!(
                EkmanBoundaryLayer::new(U10, near),
                Err(WindShearError::LatitudeNearEquator(near))
            );
        }
        for invalid in [f64::NAN, 90.5, -91.0, f64::INFINITY] {
            assert!(matches!(
                resolve(Some(invalid)),
                Err(WindShearError::InvalidLatitude(_))
            ));
        }
        assert!(resolve(Some(5.0)).is_ok() && resolve(Some(-90.0)).is_ok());
        // The messages say what to give.
        assert!(WindShearError::MissingLatitude
            .to_string()
            .contains("set latitude"));
        assert!(WindShearError::LatitudeNearEquator(3.0)
            .to_string()
            .contains("geostrophic balance"));

        let profile = WindShearProfile {
            model: WindShearModel::EkmanSpiral,
            surface_wind: WindLayer {
                altitude_m: 10.0,
                speed_mps: U10,
                direction_deg: 90.0,
            },
            ..Default::default()
        };
        assert_eq!(
            profile.try_wind_at_altitude(300.0),
            Err(WindShearError::MissingLatitude)
        );
        let equatorial = WindShearProfile {
            latitude_deg: Some(2.0),
            ..profile.clone()
        };
        assert_eq!(
            equatorial.try_wind_at_altitude(300.0),
            Err(WindShearError::LatitudeNearEquator(2.0))
        );
        // Unchecked, a profile without a latitude is its own logarithmic profile, unturned
        // (the Ekman model's surface layer), never the pre-0.52 fixed guess.
        let log = WindShearProfile {
            model: WindShearModel::Logarithmic,
            ..profile.clone()
        };
        for z in [1.0, 50.0, 300.0, 2000.0] {
            assert_eq!(profile.get_wind_at_altitude(z), log.get_wind_at_altitude(z));
        }
    }

    /// `WindShearProfile`'s Ekman model is the kernels': its own logarithmic profile, bit for
    /// bit, below h_s, and the same spiral above it.
    #[test]
    fn the_profiles_ekman_model_is_the_kernels() {
        for latitude_deg in [45.0, -30.0] {
            let profile = WindShearProfile {
                model: WindShearModel::EkmanSpiral,
                surface_wind: WindLayer {
                    altitude_m: 10.0,
                    speed_mps: U10,
                    direction_deg: 90.0,
                },
                latitude_deg: Some(latitude_deg),
                ..Default::default()
            };
            let log = WindShearProfile {
                model: WindShearModel::Logarithmic,
                ..profile.clone()
            };
            let layer = EkmanBoundaryLayer::new(U10, latitude_deg).unwrap();
            let base = crate::wind::wind_vector(U10, f64::to_radians(90.0), 0.0);
            for z in [0.5, 5.0, 10.0, 50.0, layer.surface_layer_top_m()] {
                assert_eq!(
                    profile.try_wind_at_altitude(z).unwrap(),
                    log.get_wind_at_altitude(z),
                    "{z} m"
                );
            }
            for z in [150.0, 400.0, 900.0, 1500.0] {
                let profile_wind = profile.try_wind_at_altitude(z).unwrap();
                let kernel_wind = kernel_ekman(latitude_deg).apply(base, z);
                assert!((profile_wind - kernel_wind).norm() < 1e-12, "{z} m");
                assert_eq!(profile.get_wind_at_altitude(z), profile_wind);
            }
        }
    }

    /// An explicit geostrophic wind replaces the drag law: G and its direction at its height
    /// and above, the logarithmic profile up to a tenth of that height, the spiral between,
    /// turning the way the top does. No latitude is needed.
    #[test]
    fn a_profiles_geostrophic_wind_sets_the_top() {
        let top = WindLayer {
            altitude_m: 800.0,
            speed_mps: 12.0,
            direction_deg: 110.0,
        };
        let profile = WindShearProfile {
            model: WindShearModel::EkmanSpiral,
            surface_wind: WindLayer {
                altitude_m: 10.0,
                speed_mps: U10,
                direction_deg: 90.0,
            },
            geostrophic_wind: Some(top),
            ..Default::default()
        };
        let log = WindShearProfile {
            model: WindShearModel::Logarithmic,
            ..profile.clone()
        };
        for z in [800.0, 1200.0] {
            assert!((profile.try_wind_at_altitude(z).unwrap() - top.to_vector()).norm() < 1e-12);
        }
        for z in [5.0, 80.0] {
            assert_eq!(
                profile.try_wind_at_altitude(z).unwrap(),
                log.get_wind_at_altitude(z)
            );
        }
        // Between, the direction turns from 90 toward 110 degrees: clockwise, a veer.
        let mid = profile.try_wind_at_altitude(400.0).unwrap();
        let from_deg = (-mid.z).atan2(-mid.x).to_degrees();
        assert!(from_deg > 90.0 && from_deg < 112.0, "{from_deg}");
        let invalid = WindShearProfile {
            geostrophic_wind: Some(WindLayer {
                altitude_m: 0.0,
                ..top
            }),
            ..profile
        };
        assert_eq!(
            invalid.try_wind_at_altitude(100.0),
            Err(WindShearError::InvalidGeostrophicWind)
        );
    }

    #[test]
    fn model_names_and_aliases_read_in_any_case() {
        for (name, model) in [
            ("none", WindShearModel::None),
            ("Logarithmic", WindShearModel::Logarithmic),
            ("power_law", WindShearModel::PowerLaw),
            ("power-law", WindShearModel::PowerLaw),
            ("powerlaw", WindShearModel::PowerLaw),
            ("exponential", WindShearModel::PowerLaw),
            ("ekman_spiral", WindShearModel::EkmanSpiral),
            ("Ekman-Spiral", WindShearModel::EkmanSpiral),
            ("ekman", WindShearModel::EkmanSpiral),
            ("custom_layers", WindShearModel::CustomLayers),
            ("custom-layers", WindShearModel::CustomLayers),
            ("CUSTOM", WindShearModel::CustomLayers),
        ] {
            assert_eq!(WindShearModel::from_name(name), Some(model), "{name}");
        }
        for name in WIND_SHEAR_MODEL_NAMES {
            assert_eq!(
                WindShearModel::from_name(name).unwrap().canonical_name(),
                name
            );
        }
        assert_eq!(WindShearModel::from_name("bogus"), None);
        let error = KernelShear::resolve(true, "bogus", None, &[]).unwrap_err();
        assert_eq!(error, WindShearError::UnknownModel("bogus".to_string()));
        assert!(error
            .to_string()
            .contains("none, logarithmic, power_law, ekman_spiral and custom_layers"));
        // With shear off the name is not read.
        assert_eq!(KernelShear::resolve(false, "bogus", None, &[]), Ok(None));
    }

    fn layer(altitude_m: f64, speed_mps: f64, direction_deg: f64) -> WindLayer {
        WindLayer {
            altitude_m,
            speed_mps,
            direction_deg,
        }
    }

    /// One layer is a constant wind at every height; two are interpolated linearly in vector
    /// components between their heights and held beyond them; the vertical wind passes
    /// through.
    #[test]
    fn custom_layers_are_the_wind() {
        let one = KernelShear::resolve(true, "custom_layers", None, &[layer(30.0, U10, 90.0)])
            .unwrap()
            .unwrap();
        let constant = crate::wind::wind_vector(U10, f64::to_radians(90.0), 0.0);
        for z in [-2.0, 0.0, 30.0, 500.0] {
            assert_eq!(
                one.apply(Vector3::new(0.0, 0.3, 0.0), z),
                constant + Vector3::new(0.0, 0.3, 0.0)
            );
        }

        // Given high to low: sorted.
        let two = KernelShear::resolve(
            true,
            "custom",
            None,
            &[layer(100.0, 10.0, 0.0), layer(0.0, 4.0, 90.0)],
        )
        .unwrap()
        .unwrap();
        let low = layer(0.0, 4.0, 90.0).to_vector();
        let high = layer(100.0, 10.0, 0.0).to_vector();
        assert_eq!(two.apply(Vector3::zeros(), -1.0), low);
        assert_eq!(two.apply(Vector3::zeros(), 0.0), low);
        assert_eq!(two.apply(Vector3::zeros(), 100.0), high);
        assert_eq!(two.apply(Vector3::zeros(), 250.0), high);
        let quarter = two.apply(Vector3::zeros(), 25.0);
        assert!((quarter - (low * 0.75 + high * 0.25)).norm() < 1e-12);
    }

    #[test]
    fn custom_layers_are_checked() {
        let resolve = |model: &str, layers: &[WindLayer]| {
            KernelShear::resolve(true, model, None, layers).map(|_| ())
        };
        assert_eq!(
            resolve("custom_layers", &[]),
            Err(WindShearError::MissingLayers)
        );
        assert_eq!(
            resolve("logarithmic", &[layer(0.0, 1.0, 0.0)]),
            Err(WindShearError::LayersWithoutModel)
        );
        assert_eq!(
            KernelShear::resolve(false, "custom_layers", None, &[layer(0.0, 1.0, 0.0)]).map(|_| ()),
            Err(WindShearError::LayersWithoutModel)
        );
        for (bad, field) in [
            (layer(-1.0, 1.0, 0.0), "the height"),
            (layer(f64::NAN, 1.0, 0.0), "the height"),
            (layer(1.0, -0.5, 0.0), "the speed"),
            (layer(1.0, f64::INFINITY, 0.0), "the speed"),
            (layer(1.0, 1.0, f64::NAN), "the direction"),
        ] {
            match resolve("custom_layers", &[layer(50.0, 1.0, 0.0), bad]) {
                Err(WindShearError::InvalidLayer {
                    index, field: f, ..
                }) => {
                    assert_eq!((index, f), (1, field), "{bad:?}");
                }
                other => panic!("{bad:?}: {other:?}"),
            }
        }
        assert_eq!(
            resolve(
                "custom_layers",
                &[
                    layer(20.0, 1.0, 0.0),
                    layer(5.0, 1.0, 0.0),
                    layer(20.0, 2.0, 0.0)
                ]
            ),
            Err(WindShearError::DuplicateLayerHeight {
                first: 0,
                second: 2,
                height_m: 20.0
            })
        );
        assert_eq!(
            validate_wind_layers(&[layer(9.0, 1.0, 0.0), layer(3.0, 2.0, 0.0)])
                .unwrap()
                .iter()
                .map(|l| l.altitude_m)
                .collect::<Vec<_>>(),
            vec![3.0, 9.0]
        );
    }

    /// `WindShearWindSock` flies the same Ekman model as the kernels, from its segment's
    /// wind, with the assumed muzzle height added; a custom-layer profile replaces the wind.
    #[test]
    fn the_wind_sock_turns_and_layers_the_wind() {
        let ekman = WindShearProfile {
            model: WindShearModel::EkmanSpiral,
            latitude_deg: Some(45.0),
            ..Default::default()
        };
        let sock = WindShearWindSock::new(vec![(16.09344, 0.0, 5_000.0)], Some(ekman.clone()));
        let base = sock.get_range_wind(100.0);
        for rel in [0.0, 50.0, 400.0] {
            let expected = kernel_ekman(45.0).apply(base, rel + 1.5);
            let got = sock.vector_for_position(Vector3::new(100.0, rel, 0.0));
            assert!(
                (got - expected).norm() < 1e-12,
                "{rel} m: {got:?} vs {expected:?}"
            );
        }
        assert!(sock.vector_for_position(Vector3::new(100.0, 400.0, 0.0)).z < 0.0);

        let layered = WindShearProfile {
            model: WindShearModel::CustomLayers,
            custom_layers: vec![layer(0.0, 2.0, 90.0), layer(101.5, 6.0, 90.0)],
            ..Default::default()
        };
        let sock = WindShearWindSock::new(vec![(0.0, 0.0, 5_000.0)], Some(layered));
        let mid = sock.vector_for_position(Vector3::new(10.0, 49.25, 0.0));
        assert!(
            (mid - layer(0.0, 4.0, 90.0).to_vector()).norm() < 1e-12,
            "{mid:?}"
        );
    }

    #[test]
    fn test_windsock_shear_is_independent_of_site_elevation() {
        for model in [WindShearModel::Logarithmic, WindShearModel::PowerLaw] {
            let profile = WindShearProfile {
                model,
                surface_wind: WindLayer {
                    altitude_m: 10.0,
                    speed_mps: 10.0,
                    direction_deg: 90.0,
                },
                ..Default::default()
            };
            let segments = vec![(10.0, 90.0, 1_000.0)];
            let position = Vector3::new(100.0, 10.0, 0.0);

            let sea_level = WindShearWindSock::with_shooter_altitude(
                segments.clone(),
                Some(profile.clone()),
                0.0,
            )
            .vector_for_position(position);
            let elevated =
                WindShearWindSock::with_shooter_altitude(segments, Some(profile), 1_600.0)
                    .vector_for_position(position);

            assert!(
                (sea_level - elevated).norm() < 1e-12,
                "{model:?} shear must use height above local ground, not site elevation: sea={sea_level:?}, elevated={elevated:?}"
            );
            let expected_speed = 10.0 * boundary_layer_speed_ratio(10.0, model);
            assert!((elevated.norm() - expected_speed).abs() < 1e-12);
        }
    }

    #[test]
    fn test_windsock_flat_fire_preserves_operative_wind() {
        for model in [WindShearModel::Logarithmic, WindShearModel::PowerLaw] {
            let profile = WindShearProfile {
                model,
                surface_wind: WindLayer {
                    altitude_m: 10.0,
                    speed_mps: 10.0,
                    direction_deg: 90.0,
                },
                ..Default::default()
            };
            let sock = WindShearWindSock::new(vec![(10.0, 90.0, 1_000.0)], Some(profile));

            for height_rel_launch_m in [-1.0, 0.0, 1.0, 5.0] {
                let wind = sock.vector_for_position(Vector3::new(100.0, height_rel_launch_m, 0.0));
                assert!(
                    (wind.norm() - 10.0).abs() < 1e-12,
                    "{model:?} flat-fire wind at relative height {height_rel_launch_m} m must retain the operative 10 m/s input, got {wind:?}"
                );
            }

            let aloft = sock.vector_for_position(Vector3::new(100.0, 100.0, 0.0));
            assert!(
                aloft.norm() > 10.0,
                "{model:?} shear must still increase wind well above the launch height"
            );
        }
    }

    #[test]
    fn apply_boundary_layer_shear_scales_horizontal_preserves_vertical() {
        // Height comfortably above the 10 m boundary-layer reference height, so the speed
        // ratio is meaningfully > 1.0 for both closed-form models (MBA-728 pass-through
        // contract: shear scales horizontal wind only; vertical passes through unscaled).
        let height_rel_launch_m = 100.0;
        let base = Vector3::new(-3.0, 5.0, -4.0);

        for model in [WindShearModel::Logarithmic, WindShearModel::PowerLaw] {
            let ratio = boundary_layer_speed_ratio(height_rel_launch_m, model);
            assert!(
                ratio > 1.02,
                "{model:?} ratio at {height_rel_launch_m} m should be meaningfully > 1.0, got {ratio}"
            );

            let sheared = apply_boundary_layer_shear(base, height_rel_launch_m, model);

            assert!(
                sheared.x != base.x && sheared.z != base.z,
                "{model:?}: horizontal x/z must be scaled, got sheared={sheared:?} base={base:?}"
            );
            assert!(
                (sheared.x / base.x - ratio).abs() < 1e-9,
                "{model:?}: x should scale by the boundary-layer ratio {ratio}, got {sheared:?}"
            );
            assert!(
                (sheared.z / base.z - ratio).abs() < 1e-9,
                "{model:?}: z should scale by the boundary-layer ratio {ratio}, got {sheared:?}"
            );

            // Vertical passes through EXACTLY unscaled (bit-equal), per the MBA-728 contract.
            assert_eq!(
                sheared.y.to_bits(),
                base.y.to_bits(),
                "{model:?}: vertical must pass through unscaled bit-for-bit, got {sheared:?}"
            );
            assert_eq!(sheared.y, 5.0);
        }
    }

    #[test]
    fn apply_boundary_layer_shear_zero_vertical_stays_zero() {
        // Legacy behavior: a zero vertical component must remain exactly zero after shear.
        let base = Vector3::new(-3.0, 0.0, -4.0);
        for model in [WindShearModel::Logarithmic, WindShearModel::PowerLaw] {
            let sheared = apply_boundary_layer_shear(base, 100.0, model);
            assert_eq!(sheared.y, 0.0);
        }
    }
}

#[cfg(test)]
mod fix_validation_tests {
    use super::*;
    use nalgebra::Vector3;

    #[test]
    fn test_get_wind_at_position_flat_fire_full_crosswind() {
        // Flat-fire: bullet ~1 m below line of sight, mid-range, 90deg full-value crosswind.
        // 16.09344 km/h = 4.4704 m/s (10 mph). With the fix, lateral (Z) wind must be ~full.
        let pos = Vector3::new(457.0, -1.0, 0.0); // [downrange, vertical(rel LOS), lateral]
        let segs = [crate::wind::WindSegment::new(16.09344, 90.0, 1000.0)];
        let w = get_wind_at_position(&pos, &segs, true, "logarithmic", 0.0);
        let expected = 16.09344 * crate::constants::MPS_PER_KMH; // m/s
        println!("flat-fire wind vec = {:?}, |Z| = {}", w, w.z.abs());
        assert!(
            (w.z.abs() - expected).abs() < 0.05,
            "lateral wind should be ~full {expected:.3} m/s, got {:.3}",
            w.z.abs()
        );
    }

    /// The sock scales the range segment's wind by a logarithmic or power-law profile's speed
    /// ratio, which is the profile's shape. A profile with no surface wind gave the segment's
    /// wind unscaled at every height (its sampled speed, 0, over a floor of 1e-9 m/s, floored
    /// at 1), where one with any surface wind scaled it.
    #[test]
    fn sock_scales_the_segment_wind_whatever_the_profiles_surface_wind() {
        for model in [WindShearModel::Logarithmic, WindShearModel::PowerLaw] {
            let wind_at = |surface_speed_mps: f64, height: f64| {
                let profile = WindShearProfile {
                    model,
                    surface_wind: WindLayer {
                        altitude_m: 10.0,
                        speed_mps: surface_speed_mps,
                        direction_deg: 90.0,
                    },
                    ..WindShearProfile::default()
                };
                WindShearWindSock::new(vec![(10.0, 90.0, 1000.0)], Some(profile))
                    .vector_for_position(Vector3::new(100.0, height, 0.0))
            };
            let segment_wind = crate::wind::wind_vector(10.0, 90.0_f64.to_radians(), 0.0);
            for height in [0.0_f64, 20.0, 100.0, 500.0] {
                let height_agl = height + 1.5;
                let ratio = match model {
                    WindShearModel::Logarithmic => {
                        (height_agl / 0.03).ln() / (10.0_f64 / 0.03).ln()
                    }
                    _ => (height_agl / 10.0).powf(1.0 / 7.0),
                }
                .max(1.0);
                let expected = segment_wind * ratio;
                for surface in [0.0, 1.0, 10.0] {
                    let got = wind_at(surface, height);
                    assert!(
                        (got - expected).norm() <= 1e-12 * expected.norm(),
                        "{model:?}, surface wind {surface} m/s, y {height} m: {got:?}, \
                         expected {expected:?}"
                    );
                }
            }
            assert!(
                wind_at(0.0, 100.0).norm() > 13.0,
                "{model:?}: the fixture must shear"
            );
        }
    }

    /// `try_get_wind_at_position` gives the wind the kernels fly: their segment lookup and
    /// their `KernelShear` at y + 1.5 m (a kernel's muzzle_height left at 0). With
    /// `ekman_spiral`, `get_wind_at_position` (no latitude) gives the logarithmic profile at
    /// every height; this one turns the wind above the surface layer, veering north of the
    /// equator and backing south of it.
    #[test]
    fn try_get_wind_at_position_flies_the_kernels_shear() {
        let segs = [crate::wind::WindSegment::new(36.0, 90.0, 5_000.0)];
        let wind_at = |y: f64, model: &str, latitude: Option<f64>| {
            try_get_wind_at_position(
                &Vector3::new(100.0, y, 0.0),
                &segs,
                true,
                model,
                latitude,
                &[],
            )
        };
        for (model, latitude) in [
            ("logarithmic", None),
            ("power_law", None),
            ("ekman_spiral", Some(45.0)),
            ("ekman_spiral", Some(-30.0)),
        ] {
            let kernel = KernelShear::resolve(true, model, latitude, &[])
                .unwrap()
                .unwrap();
            for y in [-1.0, 0.0, 50.0, 200.0, 800.0] {
                let flown = kernel.apply(
                    crate::trajectory_integration::wind_vector_for_range(100.0, &segs),
                    shear_height_agl_m(y, 0.0),
                );
                let got = wind_at(y, model, latitude).unwrap();
                for i in 0..3 {
                    assert_eq!(
                        got[i].to_bits(),
                        flown[i].to_bits(),
                        "{model} {latitude:?} y {y}"
                    );
                }
            }
        }

        let north = wind_at(800.0, "ekman_spiral", Some(45.0)).unwrap();
        let south = wind_at(800.0, "ekman_spiral", Some(-45.0)).unwrap();
        let log = get_wind_at_position(
            &Vector3::new(100.0, 800.0, 0.0),
            &segs,
            true,
            "ekman_spiral",
            0.0,
        );
        assert!(
            north.x.abs() > 0.5 && north.x * south.x < 0.0,
            "a crosswind turns above the surface layer, opposite ways across the equator: \
             {north:?} {south:?}"
        );
        assert!(
            (north - log).norm() > 0.5,
            "{north:?} vs the log profile {log:?}"
        );
        // Within the surface layer the spiral is the logarithmic profile.
        assert_eq!(
            wind_at(5.0, "ekman_spiral", Some(45.0)).unwrap(),
            wind_at(5.0, "logarithmic", None).unwrap()
        );

        // What the solvers refuse, this refuses.
        assert_eq!(
            wind_at(800.0, "ekman_spiral", None),
            Err(WindShearError::MissingLatitude)
        );
        assert!(wind_at(800.0, "ekman_spiral", Some(2.0)).is_err());
        assert!(matches!(
            wind_at(800.0, "bogus", None),
            Err(WindShearError::UnknownModel(_))
        ));
        // Shear off reads no model name.
        assert_eq!(
            try_get_wind_at_position(
                &Vector3::new(100.0, 800.0, 0.0),
                &segs,
                false,
                "bogus",
                None,
                &[]
            ),
            Ok(crate::trajectory_integration::wind_vector_for_range(
                100.0, &segs
            ))
        );

        // Custom layers replace the wind, and are refused beside a segment with wind.
        let layers = [
            WindLayer {
                altitude_m: 0.0,
                speed_mps: 5.0,
                direction_deg: 90.0,
            },
            WindLayer {
                altitude_m: 100.0,
                speed_mps: 15.0,
                direction_deg: 90.0,
            },
        ];
        let layered = try_get_wind_at_position(
            &Vector3::new(100.0, 48.5, 0.0),
            &[],
            true,
            "custom_layers",
            None,
            &layers,
        )
        .unwrap();
        assert!((layered.z + 10.0).abs() < 1e-12, "{layered:?}");
        assert_eq!(
            try_get_wind_at_position(
                &Vector3::new(100.0, 48.5, 0.0),
                &segs,
                true,
                "custom_layers",
                None,
                &layers
            ),
            Err(WindShearError::LayersWithEnteredWind)
        );
    }

    /// Both position helpers look the segments up in distance order, as the kernels do: given
    /// out of order, the nearer segment still governs the near range.
    #[test]
    fn position_helpers_read_segments_in_distance_order() {
        let near = crate::wind::WindSegment::new(36.0, 90.0, 200.0);
        let far = crate::wind::WindSegment::new(72.0, 270.0, 1_000.0);
        let position = Vector3::new(100.0, 0.0, 0.0);
        for segs in [[near, far], [far, near]] {
            let legacy = get_wind_at_position(&position, &segs, false, "none", 0.0);
            let checked =
                try_get_wind_at_position(&position, &segs, false, "none", None, &[]).unwrap();
            assert_eq!(legacy, checked);
            assert!(
                legacy.z < -9.9,
                "the near segment's 36 km/h from the right: {legacy:?}"
            );
        }
    }
}
