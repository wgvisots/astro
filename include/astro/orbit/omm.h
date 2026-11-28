/**********************************************************************
 * omm.h
 *
 * Copyright 2024-2026 W. Greg Visotski
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *         http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 *         limitations under the License.
 **********************************************************************/

#pragma once

#include <iosfwd>
#include <string_view>
#include <vector>

#include <boost/describe/enum.hpp>

#include "astro/export.h"
#include "astro/orbit/tle.h"

/// \file
/// General perturbations (GP) element sets in the keywords of the CCSDS Orbit Mean-elements Message (OMM,
/// CCSDS 502.0-B-3): CSV, JSON, XML and KVN (keyword = value) text, as CelesTrak and Space-Track distribute
/// them, and a reader that recognizes the format. Catalog numbers above 99999, which a two-line element set
/// cannot carry, are read in all four.
///
/// Every reader returns its element sets as astro::Tle, so Sgp4 propagates them as it does a two-line set. The
/// four formats carry the same keywords and are read by the same rules:
///
/// | OMM keyword           | Tle field          | If absent | Read as                                           |
/// |-----------------------|--------------------|-----------|---------------------------------------------------|
/// | `OBJECT_NAME`         | `name`             | empty     | text, blanks at the ends removed                  |
/// | `OBJECT_ID`           | `intlDesignator`   | empty     | "1998-067A" becomes "98067A"; other text is kept  |
/// | `EPOCH`               | `epoch`            | throws    | UTC, see below                                    |
/// | `MEAN_MOTION`         | `meanMotion`       | throws    | rev/day                                           |
/// | `ECCENTRICITY`        | `eccentricity`     | throws    |                                                   |
/// | `INCLINATION`         | `inclination`      | throws    | degrees, stored in radians                        |
/// | `RA_OF_ASC_NODE`      | `raan`             | throws    | degrees, stored in radians                        |
/// | `ARG_OF_PERICENTER`   | `argPerigee`       | throws    | degrees, stored in radians                        |
/// | `MEAN_ANOMALY`        | `meanAnomaly`      | throws    | degrees, stored in radians                        |
/// | `EPHEMERIS_TYPE`      | `ephemerisType`    | 0         | whole number                                      |
/// | `CLASSIFICATION_TYPE` | `classification`   | 'U'       | one printable character                           |
/// | `NORAD_CAT_ID`        | `satnum`           | throws    | whole number, up to 9 digits                      |
/// | `ELEMENT_SET_NO`      | `elementSetNumber` | 0         | whole number                                      |
/// | `REV_AT_EPOCH`        | `revolutionNumber` | 0         | whole number                                      |
/// | `BSTAR`               | `bstar`            | throws    | 1 / Earth radii                                   |
/// | `MEAN_MOTION_DOT`     | `meanMotionDot`    | throws    | rev/day^2, half the derivative, as in a TLE       |
/// | `MEAN_MOTION_DDOT`    | `meanMotionDdot`   | throws    | rev/day^3, a sixth of the derivative, as in a TLE |
///
/// - **Drag terms are required.** A set without `BSTAR`, `MEAN_MOTION_DOT` or `MEAN_MOTION_DDOT` throws rather
///   than propagating without drag.
/// - **Empty is absent.** A blank CSV cell, a JSON `null`, an empty XML element and a KVN keyword with nothing
///   after the '=' are all read as a keyword that is not there.
/// - **Metadata is checked when present.** `CENTER_NAME` must be `EARTH`, `REF_FRAME` `TEME`, `TIME_SYSTEM`
///   `UTC`, and `MEAN_ELEMENT_THEORY` `SGP4` (or `SGP/SGP4`, as CelesTrak's KVN writes it). Anything else throws:
///   in particular `SGP4-XP` element sets, whose B* is a different quantity and which Sgp4 cannot propagate.
///   CSV and JSON leave these keywords out, and then nothing is checked.
/// - **Other keywords are ignored**: `CCSDS_OMM_VERS`, `CREATION_DATE`, `ORIGINATOR`, `COMMENT`,
///   `USER_DEFINED_*`, covariance terms, and the extra columns Space-Track adds (`TLE_LINE1`, `DECAY_DATE`, ...).
///   A keyword of the table given twice in one set throws.
/// - **Numbers**: an optional sign, digits with at most one decimal point (".00073952" and "5." are read), and
///   an optional exponent (".90937955E-4"). "nan", "inf", hexadecimal and a value beyond the range of a double
///   (1e999, 1e-400) throw.
///   OMM values usually carry more digits than the TLE columns hold, and are kept to the full precision given.
/// - **Whole numbers** are digits only: no sign, no decimal point, at most 9 digits.
/// - **Epoch**: "YYYY-MM-DDThh:mm:ss[.d...]" or the ordinal "YYYY-DDDThh:mm:ss[.d...]", optionally ending in 'Z',
///   read by Time::fromIso8601 as UTC. An offset ("+01:00") or a time scale name throws, since `TIME_SYSTEM`
///   says the time is UTC. CelesTrak writes the epoch of a set as the day fraction of its TLE times 86400 s, so
///   on a day that ends with a leap second it names the same instant as Tle::parse reads from the TLE.
///
/// Each reader throws astro::Error naming itself first. A malformed file names the line (from 1) where it
/// goes wrong. A set that cannot be read names its position in the file (from 1), the line where it starts,
/// and the keyword at fault. A UTF-8 byte order mark at the start of the text is skipped.
///
/// Tle::line1() and line2() still write a set read from these formats, with catalog numbers 100000 to 339999 in
/// Alpha-5. They throw for a larger number, or for a value that does not fit its TLE columns.
namespace astro {
ASTRO_DLL_WARNINGS_PUSH

/// The text formats of GP element sets that detectGpFormat() tells apart.
enum class GpFormat {
    Tle,  ///< two-line or three-line element sets (Tle::parseMany)
    Csv,  ///< OMM keywords as CSV with a header row (parseOmmCsv)
    Json, ///< OMM keywords as JSON (parseOmmJson)
    Xml,  ///< CCSDS OMM XML, or an NDM holding OMMs (parseOmmXml)
    Kvn,  ///< CCSDS OMM KVN, keyword = value lines (parseOmmKvn)
};

BOOST_DESCRIBE_ENUM(GpFormat, Tle, Csv, Json, Xml, Kvn)

/// Writes "GpFormat::<enumerator>", or "GpFormat::INVALID_VALUE" for any other value.
ASTRO_EXPORT std::ostream& operator<<(std::ostream& os, GpFormat value);

/// Element sets from CSV: a header row of OMM keywords, then one row per set, as CelesTrak's FORMAT=CSV and
/// Space-Track's CSV give them. Columns are found by their header, so their order and extra columns do not
/// matter.
///
/// The text follows RFC 4180: fields separated by commas, rows by LF or CR LF. A field in double quotes may
/// hold commas, line breaks and "" for one quote. Blanks around an unquoted field are removed; inside quotes
/// they are kept. Blank lines are skipped. Throws astro::Error for a header that names a column twice, for a
/// row with more or fewer fields than the header, for an unterminated quote, and for text between a closing
/// quote and the next comma. Text with no header row gives no sets.
[[nodiscard]] ASTRO_EXPORT std::vector<Tle> parseOmmCsv(std::string_view text);

/// Element sets from JSON (RFC 8259): an array of objects, one per set, as CelesTrak's FORMAT=JSON and
/// FORMAT=JSON-PRETTY and Space-Track's JSON give them, or a single object.
///
/// A value may be a number or a string: CelesTrak writes numbers, Space-Track writes every value as a string,
/// and both are read by the same rules. `null` is absent. An array or object as the value of an ignored keyword
/// is skipped. Throws astro::Error for text that is not JSON, for a top level that is not an array or an
/// object, for an array element that is not an object, for an array or object as the value of a keyword of the
/// table, and for nesting deeper than 64 levels.
[[nodiscard]] ASTRO_EXPORT std::vector<Tle> parseOmmJson(std::string_view text);

/// Element sets from CCSDS OMM XML: an `<ndm>` whose `<omm>` children are the sets, as CelesTrak's FORMAT=XML
/// gives them, or a single `<omm>`.
///
/// Each set's keywords are the elements in `body/segment/metadata`, `body/segment/data/meanElements` and
/// `body/segment/data/tleParameters`; their attributes (`units="deg"`) are ignored. Other parts of the message,
/// and messages other than `<omm>` in an NDM, are skipped. A namespace prefix ("ndm:omm") is ignored.
///
/// The reader takes the XML that these messages use: elements, attributes, text, CDATA sections, comments,
/// processing instructions, the five predefined entities and character references (`&#233;`, `&#xE9;`).
/// Throws astro::Error for malformed XML (an unclosed or mismatched tag, an unknown entity, text outside the
/// root element), for a document type declaration (`<!DOCTYPE`), which this reader does not process, for
/// nesting deeper than 64 levels, for a root element that is neither `<ndm>` nor `<omm>`, and for an `<omm>`
/// without exactly one `body/segment`.
[[nodiscard]] ASTRO_EXPORT std::vector<Tle> parseOmmXml(std::string_view text);

/// Element sets from CCSDS OMM KVN: lines of `KEYWORD = value`, as CelesTrak's FORMAT=KVN gives them. Each set
/// starts with its `CCSDS_OMM_VERS` line and runs to the next one.
///
/// Blank lines and `COMMENT` lines are skipped. A unit in square brackets after a value
/// (`MEAN_MOTION = 15.5 [rev/day]`) is removed, except from `OBJECT_NAME` and `OBJECT_ID`, where brackets are part
/// of the text (`COSMOS 2433 [GLONASS-M]`). Throws astro::Error for a keyword line before the first
/// `CCSDS_OMM_VERS`, and for a line that is not blank, not a comment and has no '='.
[[nodiscard]] ASTRO_EXPORT std::vector<Tle> parseOmmKvn(std::string_view text);

/// The format of `text`, from its first characters (after a UTF-8 byte order mark and blanks):
///
/// | Text starts with                                        | Format          |
/// |---------------------------------------------------------|-----------------|
/// | '<'                                                     | GpFormat::Xml   |
/// | '[' or '{'                                              | GpFormat::Json  |
/// | a first line with a comma and the word NORAD_CAT_ID     | GpFormat::Csv   |
/// | `CCSDS_OMM_VERS` followed by '='                        | GpFormat::Kvn   |
/// | anything else, empty text included                      | GpFormat::Tle   |
///
/// It looks at the start only: the parser for the format it returns decides whether the rest is valid.
[[nodiscard]] ASTRO_EXPORT GpFormat detectGpFormat(std::string_view text) noexcept;

/// Element sets from text in any of the five formats, chosen by detectGpFormat(): parseOmmCsv, parseOmmJson,
/// parseOmmXml, parseOmmKvn, or Tle::parseMany(text, verifyChecksum). `verifyChecksum` is used for TLE text
/// only. Throws astro::Error as the parser it uses does. Text in none of the formats is read as TLE text and
/// throws there, quoting its first line: CelesTrak's "No GP data found", for example, is not an empty result.
[[nodiscard]] ASTRO_EXPORT std::vector<Tle> parseGpData(std::string_view text, bool verifyChecksum = true);

ASTRO_DLL_WARNINGS_POP
} // namespace astro
