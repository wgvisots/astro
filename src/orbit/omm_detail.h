/**********************************************************************
 * omm_detail.h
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

#include <cstddef>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "astro/core/error.h"
#include "astro/orbit/tle.h"

namespace astro::detail {

/// One element set as a reader found it: its keywords and their values as text, in the order they came,
/// before any of them is interpreted. A value that is empty stands for a keyword that is absent. Each of the
/// four OMM readers (omm.cpp, omm_json.cpp, omm_xml.cpp) produces these and ommToTle() turns them into a Tle,
/// so that the formats differ only in how the text is laid out.
struct OmmRecord {
    std::vector<std::pair<std::string, std::string>> fields;  ///< (keyword, value), in the order read
    std::size_t                                      line{0}; ///< line of the text where the set starts (from 1)
};

/// The Tle that `record` describes, by the rules in omm.h. `function` names the public reader for the error
/// messages and `index` is the set's position in the text (from 1). Throws astro::Error naming both, the line
/// and the keyword at fault.
[[nodiscard]] Tle ommToTle(const OmmRecord& record, const char* function, std::size_t index);

/// Whether ommToTle() reads `key` (it is a keyword of the table in omm.h).
[[nodiscard]] bool isOmmKeyword(std::string_view key) noexcept;

/// All of `records` through ommToTle(), numbered from 1.
[[nodiscard]] inline std::vector<Tle> ommToTles(const std::vector<OmmRecord>& records, const char* function) {
    std::vector<Tle> out;
    out.reserve(records.size());
    for (std::size_t i = 0; i < records.size(); ++i) {
        out.push_back(ommToTle(records[i], function, i + 1));
    }
    return out;
}

/// `text` without a UTF-8 byte order mark at its start.
[[nodiscard]] inline std::string_view skipByteOrderMark(std::string_view text) {
    if (text.substr(0, 3) == "\xEF\xBB\xBF") {
        text.remove_prefix(3);
    }
    return text;
}

/// `s` without the blanks (space, tab, CR, LF) at its two ends.
[[nodiscard]] inline std::string_view trimBlanks(std::string_view s) {
    const auto blank = [](char c) { return c == ' ' || c == '\t' || c == '\r' || c == '\n'; };
    while (!s.empty() && blank(s.front())) {
        s.remove_prefix(1);
    }
    while (!s.empty() && blank(s.back())) {
        s.remove_suffix(1);
    }
    return s;
}

/// Throws astro::Error "`function`: line `line`: `what`", the form of every error a reader finds in the layout
/// of its text.
[[noreturn]] inline void throwAtLine(const char* function, std::size_t line, const std::string& what) {
    throw Error(std::string(function) + ": line " + std::to_string(line) + ": " + what);
}

/// The JSON and XML readers. They return the records and leave ommToTle() to the caller (omm.cpp).
[[nodiscard]] std::vector<OmmRecord> readOmmJson(std::string_view text);
[[nodiscard]] std::vector<OmmRecord> readOmmXml(std::string_view text);

} // namespace astro::detail
