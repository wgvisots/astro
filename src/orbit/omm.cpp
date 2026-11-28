/**********************************************************************
 * omm.cpp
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

#include "astro/orbit/omm.h"

#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <optional>
#include <ostream>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#include "astro/core/angle.h"
#include "astro/core/error.h"
#include "astro/orbit/tle.h"
#include "astro/time/time.h"
#include "core/enum_io.h"
#include "omm_detail.h"

namespace astro {

namespace detail {

namespace {

bool isDigit(char c) {
    return c >= '0' && c <= '9';
}

// The keywords of the table in omm.h, which ommToTle reads. Any other keyword is ignored. kKeyNames[k] is the
// keyword of Key k.
// clang-format off
enum Key : std::size_t {
    ObjectName,
    ObjectId,
    CenterName,
    RefFrame,
    TimeSystem,
    Theory,
    Epoch,
    MeanMotion,
    Eccentricity,
    Inclination,
    Raan,
    ArgPericenter,
    MeanAnomaly,
    EphemerisType,
    Classification,
    CatalogNumber,
    ElementSetNo,
    RevAtEpoch,
    Bstar,
    MeanMotionDot,
    MeanMotionDdot,
    KeyCount
};
constexpr std::array<std::string_view, KeyCount> kKeyNames = {
    /* ObjectName     */ "OBJECT_NAME",
    /* ObjectId       */ "OBJECT_ID",
    /* CenterName     */ "CENTER_NAME",
    /* RefFrame       */ "REF_FRAME",
    /* TimeSystem     */ "TIME_SYSTEM",
    /* Theory         */ "MEAN_ELEMENT_THEORY",
    /* Epoch          */ "EPOCH",
    /* MeanMotion     */ "MEAN_MOTION",
    /* Eccentricity   */ "ECCENTRICITY",
    /* Inclination    */ "INCLINATION",
    /* Raan           */ "RA_OF_ASC_NODE",
    /* ArgPericenter  */ "ARG_OF_PERICENTER",
    /* MeanAnomaly    */ "MEAN_ANOMALY",
    /* EphemerisType  */ "EPHEMERIS_TYPE",
    /* Classification */ "CLASSIFICATION_TYPE",
    /* CatalogNumber  */ "NORAD_CAT_ID",
    /* ElementSetNo   */ "ELEMENT_SET_NO",
    /* RevAtEpoch     */ "REV_AT_EPOCH",
    /* Bstar          */ "BSTAR",
    /* MeanMotionDot  */ "MEAN_MOTION_DOT",
    /* MeanMotionDdot */ "MEAN_MOTION_DDOT",
};
// clang-format on

// Reads one record. Each method throws astro::Error whose message starts with the reader, the set and the line,
// and names the keyword at fault.
class RecordReader {
public:
    RecordReader(const OmmRecord& record, const char* function, std::size_t index)
        : function_(function)
        , index_(index)
        , line_(record.line) {
        for (const auto& [key, value] : record.fields) {
            for (std::size_t k = 0; k < KeyCount; ++k) {
                if (key != kKeyNames[k]) {
                    continue;
                }
                if (values_[k]) {
                    fail(std::string(key) + " is given twice");
                }
                values_[k] = std::string(trimBlanks(value));
            }
        }
    }

    // The value of `key`, or nothing if it is absent or empty.
    [[nodiscard]] std::optional<std::string_view> text(Key key) const {
        if (!values_[key] || values_[key]->empty()) {
            return std::nullopt;
        }
        return std::string_view(*values_[key]);
    }

    [[nodiscard]] std::string_view required(Key key) const {
        const auto value = text(key);
        if (!value) {
            fail(std::string("no ") + std::string(kKeyNames[key]));
        }
        return *value;
    }

    // A number: an optional sign, digits with at most one decimal point, an optional exponent (see omm.h).
    [[nodiscard]] double real(Key key) const {
        const std::string_view s      = required(key);
        std::size_t            i      = (s[0] == '+' || s[0] == '-') ? 1 : 0;
        const std::size_t      start  = i;
        std::size_t            digits = 0;
        while (i < s.size() && isDigit(s[i])) {
            ++i, ++digits;
        }
        if (i < s.size() && s[i] == '.') {
            ++i;
            while (i < s.size() && isDigit(s[i])) {
                ++i, ++digits;
            }
        }
        bool ok = digits > 0;
        if (ok && i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
            ++i;
            if (i < s.size() && (s[i] == '+' || s[i] == '-')) {
                ++i;
            }
            std::size_t exponentDigits = 0;
            while (i < s.size() && isDigit(s[i])) {
                ++i, ++exponentDigits;
            }
            ok = exponentDigits > 0;
        }
        if (!ok || i != s.size()) {
            bad(key, s, "is not a number");
        }
        // std::from_chars takes no '+' and follows no locale; it rounds the decimal number correctly.
        double v             = 0.0;
        const auto [ptr, ec] = std::from_chars(s.data() + start, s.data() + s.size(), v, std::chars_format::general);
        if (ec != std::errc{} || ptr != s.data() + s.size() || !std::isfinite(v)) {
            bad(key, s, "does not fit a double");
        }
        return s[0] == '-' ? -v : v;
    }

    // A whole number: digits only, at most 9 of them, so it fits an int. `fallback` if absent.
    [[nodiscard]] int whole(Key key, std::optional<int> fallback) const {
        const auto value = text(key);
        if (!value) {
            if (!fallback) {
                fail(std::string("no ") + std::string(kKeyNames[key]));
            }
            return *fallback;
        }
        const std::string_view s = *value;
        if (s.size() > 9) {
            bad(key, s, "has more than 9 digits");
        }
        int v = 0;
        for (const char c : s) {
            if (!isDigit(c)) {
                bad(key, s, "is not a whole number (digits only)");
            }
            v = 10 * v + (c - '0');
        }
        return v;
    }

    // A metadata keyword that, when present, must be one of `allowed`.
    void expect(Key key, std::initializer_list<std::string_view> allowed, const char* why) const {
        const auto value = text(key);
        if (!value) {
            return;
        }
        for (const std::string_view a : allowed) {
            if (*value == a) {
                return;
            }
        }
        bad(key, *value, why);
    }

    // The epoch (see omm.h): a calendar or ordinal date, 'T', a time of day, and optionally 'Z'.
    [[nodiscard]] Time epoch() const {
        const std::string_view s  = required(Epoch);
        const std::size_t      t  = s.find('T');
        bool                   ok = t != std::string_view::npos && t > 0 && t + 1 < s.size();
        for (std::size_t i = 0; ok && i < s.size(); ++i) {
            const char c    = s[i];
            const bool last = i + 1 == s.size();
            ok = isDigit(c) || (i < t && c == '-') || i == t || (i > t && (c == ':' || c == '.')) || (last && c == 'Z');
        }
        if (!ok) {
            bad(Epoch, s, "is not a UTC date and time (YYYY-MM-DDThh:mm:ss, with no offset or time scale)");
        }
        try {
            return Time::fromIso8601(s, TimeScale::UTC);
        } catch (const Error& e) {
            bad(Epoch, s, std::string("cannot be read (") + e.what() + ")");
        }
    }

    // OBJECT_ID in the TLE's form: "1998-067A" becomes "98067A". Other text is kept as it is.
    [[nodiscard]] std::string designator() const {
        const auto value = text(ObjectId);
        if (!value) {
            return {};
        }
        const std::string_view s      = *value;
        const auto             upper  = [](char c) { return c >= 'A' && c <= 'Z'; };
        bool                   cospar = s.size() >= 9 && s.size() <= 11 && s[4] == '-';
        for (std::size_t i = 0; cospar && i < s.size(); ++i) {
            cospar = i == 4 || (i < 8 ? isDigit(s[i]) : upper(s[i]));
        }
        if (cospar) {
            return std::string(s.substr(2, 2)) + std::string(s.substr(5));
        }
        return std::string(s);
    }

    [[noreturn]] void bad(Key key, std::string_view value, const std::string& why) const {
        fail(std::string(kKeyNames[key]) + " '" + std::string(value) + "' " + why);
    }

    [[noreturn]] void fail(const std::string& what) const {
        throw Error(std::string(function_) + ": element set " + std::to_string(index_) + " (line "
                    + std::to_string(line_) + "): " + what);
    }

private:
    const char*                                      function_;
    std::size_t                                      index_;
    std::size_t                                      line_;
    std::array<std::optional<std::string>, KeyCount> values_;
};

} // namespace

bool isOmmKeyword(std::string_view key) noexcept {
    for (const std::string_view name : kKeyNames) {
        if (key == name) {
            return true;
        }
    }
    return false;
}

Tle ommToTle(const OmmRecord& record, const char* function, std::size_t index) {
    const RecordReader r(record, function, index);
    r.expect(CenterName, {"EARTH"}, "is not EARTH (SGP4 elements are geocentric)");
    r.expect(RefFrame, {"TEME"}, "is not TEME (the frame of SGP4 elements)");
    r.expect(TimeSystem, {"UTC"}, "is not UTC (the time system of SGP4 elements)");
    r.expect(Theory,
             {"SGP4", "SGP/SGP4"},
             "is not SGP4 (only SGP4 elements are read: SGP4-XP elements need the SGP4-XP propagator)");

    Tle t;
    t.name           = std::string(r.text(ObjectName).value_or(""));
    t.intlDesignator = r.designator();
    t.epoch          = r.epoch();
    t.meanMotion     = r.real(MeanMotion);
    t.eccentricity   = r.real(Eccentricity);
    t.inclination    = degToRad(r.real(Inclination));
    t.raan           = degToRad(r.real(Raan));
    t.argPerigee     = degToRad(r.real(ArgPericenter));
    t.meanAnomaly    = degToRad(r.real(MeanAnomaly));
    t.ephemerisType  = r.whole(EphemerisType, 0);
    if (const auto c = r.text(Classification)) {
        if (c->size() != 1 || (*c)[0] < '!' || (*c)[0] > '~') {
            r.bad(Classification, *c, "is not one printable character");
        }
        t.classification = (*c)[0];
    }
    t.satnum           = r.whole(CatalogNumber, std::nullopt);
    t.elementSetNumber = r.whole(ElementSetNo, 0);
    t.revolutionNumber = r.whole(RevAtEpoch, 0);
    t.bstar            = r.real(Bstar);
    t.meanMotionDot    = r.real(MeanMotionDot);
    t.meanMotionDdot   = r.real(MeanMotionDdot);
    return t;
}

namespace {

// ---------------------------------------------------------------------------------------------------------------
// CSV (RFC 4180)
// ---------------------------------------------------------------------------------------------------------------

constexpr const char* kCsv = "parseOmmCsv";

// Splits CSV text into rows of fields. A row records the line it starts on. Blank lines give no row.
struct CsvRow {
    std::vector<std::string> fields;
    std::size_t              line{0};
};

std::vector<CsvRow> splitCsv(std::string_view text) {
    std::vector<CsvRow> rows;
    std::size_t         i = 0, line = 1;
    while (i < text.size()) {
        CsvRow row;
        row.line = line;
        // A line with nothing but blanks is skipped.
        std::size_t end = i;
        while (end < text.size() && (text[end] == ' ' || text[end] == '\t' || text[end] == '\r')) {
            ++end;
        }
        if (end == text.size() || text[end] == '\n') {
            i = end + 1;
            ++line;
            continue;
        }
        bool rowDone = false;
        while (!rowDone) {
            std::string field;
            // Blanks before the field.
            while (i < text.size() && (text[i] == ' ' || text[i] == '\t')) {
                ++i;
            }
            if (i < text.size() && text[i] == '"') {
                const std::size_t openLine = line;
                ++i;
                while (true) {
                    if (i == text.size()) {
                        throwAtLine(kCsv, openLine, "a quoted field is not closed");
                    }
                    const char c = text[i++];
                    if (c == '"') {
                        if (i < text.size() && text[i] == '"') {
                            field += '"';
                            ++i;
                            continue;
                        }
                        break;
                    }
                    if (c == '\n') {
                        ++line;
                    }
                    field += c;
                }
                while (i < text.size() && (text[i] == ' ' || text[i] == '\t' || text[i] == '\r')) {
                    ++i;
                }
                if (i < text.size() && text[i] != ',' && text[i] != '\n') {
                    throwAtLine(kCsv, line, "text after the closing quote of a field");
                }
            } else {
                while (i < text.size() && text[i] != ',' && text[i] != '\n') {
                    if (text[i] == '"') {
                        throwAtLine(kCsv, line, "a quote inside a field that does not start with one");
                    }
                    field += text[i++];
                }
                field = std::string(trimBlanks(field));
            }
            row.fields.push_back(std::move(field));
            if (i == text.size()) {
                rowDone = true;
            } else if (text[i] == ',') {
                ++i;
            } else { // '\n'
                ++i;
                ++line;
                rowDone = true;
            }
        }
        rows.push_back(std::move(row));
    }
    return rows;
}

// ---------------------------------------------------------------------------------------------------------------
// KVN
// ---------------------------------------------------------------------------------------------------------------

constexpr const char* kKvn = "parseOmmKvn";

std::vector<OmmRecord> readKvn(std::string_view text) {
    std::vector<OmmRecord> records;
    std::size_t            line = 0;
    while (!text.empty()) {
        ++line;
        const std::size_t      newline = text.find('\n');
        const std::string_view raw     = text.substr(0, newline);
        text.remove_prefix(newline == std::string_view::npos ? text.size() : newline + 1);

        const std::string_view t = trimBlanks(raw);
        if (t.empty() || t == "COMMENT" || t.substr(0, 8) == "COMMENT " || t.substr(0, 8) == "COMMENT\t") {
            continue;
        }
        const std::size_t eq = t.find('=');
        if (eq == std::string_view::npos) {
            throwAtLine(kKvn, line, "not a 'KEYWORD = value' line");
        }
        const std::string_view key   = trimBlanks(t.substr(0, eq));
        std::string_view       value = trimBlanks(t.substr(eq + 1));
        if (key.empty()) {
            throwAtLine(kKvn, line, "no keyword before the '='");
        }
        // A unit in square brackets at the end: "15.5 [rev/day]". Not in the two text keywords, whose values may end
        // in brackets of their own ("COSMOS 2433 [GLONASS-M]").
        if (!value.empty() && value.back() == ']' && key != "OBJECT_NAME" && key != "OBJECT_ID") {
            const std::size_t open = value.rfind('[');
            if (open != std::string_view::npos) {
                value = trimBlanks(value.substr(0, open));
            }
        }
        if (key == "CCSDS_OMM_VERS") {
            records.push_back(OmmRecord{{}, line});
        } else if (records.empty()) {
            throwAtLine(kKvn, line, std::string(key) + " before the first CCSDS_OMM_VERS line");
        }
        records.back().fields.emplace_back(std::string(key), std::string(value));
    }
    return records;
}

} // namespace

} // namespace detail

std::ostream& operator<<(std::ostream& os, GpFormat value) {
    return detail::writeEnum(os, "GpFormat", value);
}

std::vector<Tle> parseOmmCsv(std::string_view text) {
    const std::vector<detail::CsvRow> rows = detail::splitCsv(detail::skipByteOrderMark(text));
    if (rows.empty()) {
        return {};
    }
    const std::vector<std::string>& header = rows.front().fields;
    for (std::size_t a = 0; a < header.size(); ++a) {
        for (std::size_t b = a + 1; b < header.size(); ++b) {
            if (!header[a].empty() && header[a] == header[b]) {
                detail::throwAtLine(detail::kCsv, rows.front().line, "the header names " + header[a] + " twice");
            }
        }
    }
    std::vector<detail::OmmRecord> records;
    for (std::size_t r = 1; r < rows.size(); ++r) {
        const detail::CsvRow& row = rows[r];
        if (row.fields.size() != header.size()) {
            detail::throwAtLine(detail::kCsv,
                                row.line,
                                std::to_string(row.fields.size()) + " fields; the header has "
                                    + std::to_string(header.size()));
        }
        detail::OmmRecord record{{}, row.line};
        for (std::size_t c = 0; c < header.size(); ++c) {
            record.fields.emplace_back(header[c], row.fields[c]);
        }
        records.push_back(std::move(record));
    }
    return detail::ommToTles(records, detail::kCsv);
}

std::vector<Tle> parseOmmJson(std::string_view text) {
    return detail::ommToTles(detail::readOmmJson(text), "parseOmmJson");
}

std::vector<Tle> parseOmmXml(std::string_view text) {
    return detail::ommToTles(detail::readOmmXml(text), "parseOmmXml");
}

std::vector<Tle> parseOmmKvn(std::string_view text) {
    return detail::ommToTles(detail::readKvn(detail::skipByteOrderMark(text)), detail::kKvn);
}

GpFormat detectGpFormat(std::string_view text) noexcept {
    const std::string_view t = detail::trimBlanks(detail::skipByteOrderMark(text));
    if (t.empty()) {
        return GpFormat::Tle;
    }
    if (t.front() == '<') {
        return GpFormat::Xml;
    }
    if (t.front() == '[' || t.front() == '{') {
        return GpFormat::Json;
    }
    const std::string_view firstLine = t.substr(0, t.find('\n'));
    if (firstLine.find(',') != std::string_view::npos && firstLine.find("NORAD_CAT_ID") != std::string_view::npos) {
        return GpFormat::Csv;
    }
    constexpr std::string_view kvnStart = "CCSDS_OMM_VERS";
    if (firstLine.substr(0, kvnStart.size()) == kvnStart
        && detail::trimBlanks(firstLine.substr(kvnStart.size())).substr(0, 1) == "=") {
        return GpFormat::Kvn;
    }
    return GpFormat::Tle;
}

std::vector<Tle> parseGpData(std::string_view text, bool verifyChecksum) {
    switch (detectGpFormat(text)) {
    case GpFormat::Csv:  return parseOmmCsv(text);
    case GpFormat::Json: return parseOmmJson(text);
    case GpFormat::Xml:  return parseOmmXml(text);
    case GpFormat::Kvn:  return parseOmmKvn(text);
    case GpFormat::Tle:  break;
    }
    return Tle::parseMany(text, verifyChecksum);
}

} // namespace astro
