/* ballistics-engine JSON command bridge — C ABI.
 *
 * One request/response exchange per call. The request is a UTF-8 JSON envelope:
 *
 *   { "api_version": 1, "command": "meta.capabilities" }
 *   { "api_version": 1, "command": "solve", "request": { ...solve-json v1... } }
 *
 * The response is always a UTF-8 JSON envelope. On success:
 *
 *   { "ok": true, "api_version": 1, "engine_version": "...",
 *     "command": "...", "result": { ... } }
 *
 * On ANY failure (invalid UTF-8, malformed JSON, unknown command, command
 * failure, internal error) the failure is reported IN-BAND:
 *
 *   { "ok": false, "api_version": 1, "engine_version": "...",
 *     "error": { "code": "...", "message": "...", "details": { ... } } }
 *
 * Branch on "ok" and "error"."code" rather than on which fields are present:
 * a request refused before it reaches the bridge — one whose bytes are not
 * UTF-8, or a NULL pointer — is answered by this ABI layer with the minimal
 * shape, "ok"/"api_version"/"error", and carries no "engine_version".
 *
 * "details" appears only when "code" is "command_failed", and not always then.
 * Its shape depends on the command:
 *
 *   - "solve" and "atmosphere.density_altitude": the command's whole solve-json
 *     error envelope, so the code to branch on is error.details.error.code:
 *
 *       "details": { "schema_version": 1, "status": "error",
 *                    "error": { "code": "invalid_value", "message": "...",
 *                               "path": "$.atmosphere.latitude_rad",
 *                               "line": null, "column": null } }
 *
 *     "path" is a string, or JSON null when no one field is at fault (as with
 *     "solve_failed"). "line" and "column" are null: malformed JSON fails the
 *     envelope itself first, as "invalid_json". The outer "message" is
 *     "solve request rejected" when the solve-json decoder refused the
 *     document, "solve failed" when the solve service refused or could not
 *     finish it, and "atmosphere.density_altitude request rejected" for every
 *     refusal of that command.
 *   - A refused station reading or air, on every command that takes one
 *     ("card.*", "true.fit", "true.dsf", "true.plan", "true.wind",
 *     "profile.import_a7p", "profile.export_a7p"; since 0.50.0): the same
 *     solve-json error envelope, with error.details.error.code "invalid_value"
 *     at the path of the member to blame in that command's own request, the
 *     message naming it in the request's own units ("$.humidity",
 *     "$.model.humidity_pct", "$.humidity_pct", "a7p:c_zero_air_humidity", or
 *     the temperature, pressure or altitude member when that is the reading
 *     to blame: a temperature at or below absolute zero, or outside
 *     173.15-373.15 K for air that cannot exist; a pressure at or below 0;
 *     for impossible air outside the troposphere, the pressure or altitude
 *     that put the station there: "pressure = -1 inHg: pressure must be greater than 0").
 *     A command whose details carry a flat
 *     "reason" keeps it beside "error" ("invalid_input" for true.dsf,
 *     "invalid_request" for true.plan, "field" for profile.export_a7p). The
 *     outer "message" leads with the cause: "card.come_ups failed: humidity =
 *     100 at 212 °F and 29.92 inHg: no such air exists: ...". "solve" and
 *     "atmosphere.density_altitude" give the same refusal at their own
 *     "$.atmosphere.relative_humidity" (or "temperature_k", "pressure_pa",
 *     "altitude_m"), the same path from both for the same atmosphere.
 *   - "reticle.describe", "reticle.hold", "reticle.holds", "reticle.import",
 *     "true.dsf", "true.plan", "true.dial_plan" and "profile.export_a7p": a
 *     flat object with a machine-readable "reason", plus the offending values
 *     when the error has any.
 *   - Every other failure: no "details"; the reason is in "message" alone.
 *
 * Messages are text for a person; branch on codes. Per command, with a Kotlin
 * unwrap: docs/ANDROID_JNI_BRIDGE.md, "Reading a failure".
 *
 * Station air, per command: station pressure is finite and positive, station
 * altitude finite, and temperature finite and above absolute zero. A density altitude is
 * finite and resolves to a station that can exist. The combined humid air must
 * exist too. No card, truing or solve command imposes a narrower weather range.
 * A refusal discovered in flight keeps the request field and its units, just
 * as an initial station refusal does. A QNH is quoted as sent, with its reduced
 * station pressure identified separately.
 *
 * atmosphere.density_altitude answers beyond the troposphere: pressure_altitude
 * walks the same ICAO layers as air_at outside the troposphere band; faa_rule
 * keeps the NWS formula's continuation plus the FAA temperature correction;
 * density_matched finds equal density in the standard layers. The Rust
 * nws_pressure_altitude_ft still reports the NWS continuation, not the layers.
 * See docs/ATMOSPHERE_DENSITY_ALTITUDE.md for measured request/response examples.
 *
 * File-format bounds are separate: profile.export_a7p retains the .a7p format's
 * -100..100 C and 300..1500 hPa bounds. Import reads absent or zero pressure as
 * omitted and absent humidity as dry air. These are not solve acceptance bounds.
 * This header's JSON bridge reports refusals in the envelope described above;
 * scalar and struct C APIs keep their existing NULL, NaN or status signals.
 *
 * Relative humidity, per command. One rule: a field named "relative_humidity"
 * (the SI wire of solve-json v1, beside temperature_k and pressure_pa) is a
 * FRACTION, 0 to 1 (0.5 = 50 %); every other humidity is a PERCENT, 0 to 100
 * (50 = 50 %). No field takes the other unit, and none guesses the unit from
 * the size of the number: 50 sent as a fraction is refused, and 0.5 sent as a
 * percent is 0.5 %. A reading up to 5 points outside the range (0.05 as a
 * fraction) is the saturated or dry air it reads and is used exactly as 100 %
 * or 0 %, so a sensor that reads 102 % in fog never fails a call. A value
 * farther out, or not finite, is refused, never clamped, and so is air that
 * cannot exist (a humidity needing more water-vapour pressure than the air's
 * total pressure), by one rule on every command, profile.validate and the
 * .a7p import and export included. A refusal states the band it enforces:
 * "relative humidity must be a percent from 0 to 100 (a sensor reading from
 * -5 to 105 is read as 0 or 100)", or in fraction units on the SI wire.
 * "if omitted" is what an absent field means; "required" means its absence
 * is refused.
 *
 *   command                      humidity field                unit      if omitted
 *   solve                        atmosphere.relative_humidity  fraction  0.5
 *   atmosphere.density_altitude  atmosphere.relative_humidity  fraction  0.5
 *   card.come_ups                humidity                      percent   50
 *   card.range_table             humidity                      percent   50
 *   card.wind                    humidity                      percent   50
 *   card.pdf                     humidity                      percent   50
 *   profile.validate             humidity                      percent   50
 *   profile.normalize            humidity                      percent   50
 *   profile.import_a7p           a7p:c_zero_air_humidity       percent   0
 *   profile.export_a7p           humidity                      percent   50
 *   true.fit                     model.humidity_pct            percent   required
 *   true.dsf                     model.humidity_pct            percent   required
 *   true.plan                    model.humidity_pct            percent   required
 *   true.wind                    humidity_pct                  percent   required
 *   true.tall_target             -                             none      -
 *   true.dial_plan               -                             none      -
 *   meta.capabilities            -                             none      -
 *   meta.version                 -                             none      -
 *   reticle.catalog              -                             none      -
 *   reticle.describe             -                             none      -
 *   reticle.hold                 -                             none      -
 *   reticle.holds                -                             none      -
 *   reticle.import               -                             none      -
 *   bc5d.info                    -                             none      -
 *
 * card.* defaults that differ from the CLI. Four card request fields, when
 * omitted, are not the CLI's card defaults, and none will change (a saved
 * card replays its stored request): "drag_model" is G7 (the CLI's is G1, so
 * a G1 BC sent without "drag_model":"g1" is flown as a G7 BC), "sight_height"
 * is 1.5 in / 38 mm (the CLI's is 2 in / 50 mm), card.range_table flies still
 * air without "wind_speed" and "wind_direction_deg" (the CLI's range-table
 * flies 10 mph, or 10 m/s metric, from 90 degrees), and "altitude" is metres
 * unless "altitude_unit" says otherwise (the CLI's imperial --altitude is
 * feet). To print the CLI's card, send all four. solve's own: an omitted
 * "sight_height_m" is 0.05 m (the CLI's imperial default is 2 in, 0.0508 m),
 * and an omitted "muzzle_height_m" / "ground_threshold_m" (0 / -100 m) flies
 * to max_range_m where the CLI's trajectory ends at the ground 60 in below
 * its bore. See docs/ANDROID_JNI_BRIDGE.md and docs/SOLVE_JSON_V1.md.
 *
 * The profile.* humidity is the stored profile's own "humidity" key.
 * profile.validate reports one outside the band, or stored air that cannot
 * exist, as a warning (valid: false) rather than an error; profile.export_a7p
 * refuses either; profile.normalize echoes it unchanged, since it
 * re-serializes the document and reads nothing. Both echo the STORED value,
 * and for a stored sensor reading outside 0-100 that flies as an end (102,
 * -5) both add "flown_humidity", the percent a flight of the profile flies
 * (100, 0); the member is absent otherwise (since 0.50.0).
 * profile.export_a7p writes that end. profile.import_a7p reads the
 * file's whole-percent air humidity field (c_zero_air_humidity, as the
 * import report's "mapped" rows name it): an absent one is 0 %, the format's
 * own meaning, because the file writes 0 by omitting the field. A file whose
 * air cannot exist is refused.
 *
 * Contract:
 *   - The calls NEVER return NULL and NEVER throw/abort; check "ok" in the JSON.
 *   - The caller owns the input buffer; the engine does not retain it.
 *   - Every returned pointer must be released exactly once with
 *     ballistics_bridge_free(). Freeing NULL is a no-op.
 *   - Calls are thread-safe and independent; there is no shared mutable state.
 *   - Requests larger than 1 MiB are rejected with code "resource_limit".
 *   - Feature-detect with the "meta.capabilities" command instead of assuming a
 *     command list; builds differ (e.g. "pdf", "profile-import").
 *
 * ANDROID / JNI: call ballistics_bridge_call_n with the bytes of a Kotlin
 * String.toByteArray(Charsets.UTF_8), and return the response as a jbyteArray.
 * JNI's own string conversions — GetStringUTFChars AND GetStringUTFRegion —
 * produce MODIFIED UTF-8, which this ABI refuses as invalid UTF-8 the first
 * time a user types a character above U+FFFF, and NewStringUTF expects modified
 * UTF-8 on the way back. Worked Kotlin + C example, and why:
 * docs/ANDROID_JNI_BRIDGE.md.
 */

#ifndef BALLISTICS_BRIDGE_H
#define BALLISTICS_BRIDGE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Process one bridge request (NUL-terminated UTF-8 JSON envelope). */
char *ballistics_bridge_call(const char *request_json);

/* Length-explicit variant for buffers that are not NUL-terminated. */
char *ballistics_bridge_call_n(const uint8_t *request, size_t len);

/* Release a response returned by either call. NULL is a no-op. */
void ballistics_bridge_free(char *response);

#ifdef __cplusplus
}
#endif

#endif /* BALLISTICS_BRIDGE_H */
