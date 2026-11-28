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

// Fuzz target: GP element sets in the OMM formats (CSV, JSON, XML, KVN), and SGP4 on whatever parses.

#include <cmath>
#include <string>
#include <vector>

#include "astro/orbit/omm.h"
#include "astro/orbit/sgp4.h"
#include "common.h"

using namespace astro;

namespace {

// Each set that parses must be written as two TLE lines that parse again to the same lines, or be refused with
// astro::Error; SGP4 must give a finite state with status Ok, another status, or astro::Error.
void check(const std::vector<Tle>& sets) {
    for (const Tle& tle : sets) {
        try {
            const std::string l1 = tle.line1(), l2 = tle.line2();
            fuzz::require(l1.size() == 69 && l2.size() == 69);
            const Tle again = Tle::parse(l1, l2, tle.name, true);
            fuzz::require(again.satnum == tle.satnum && again.line1() == l1 && again.line2() == l2);
        } catch (const Error&) {
        }
        try {
            const Sgp4 sgp4(tle);
            for (double dt : {0.0, 60.0, -86400.0, 864000.0}) { // seconds
                const auto [s, status] = sgp4.tryPropagate(dt);
                if (status == Sgp4Status::Ok) {
                    fuzz::require(std::isfinite(s.r.x + s.r.y + s.r.z + s.v.x + s.v.y + s.v.z));
                }
            }
        } catch (const Error&) {
        }
    }
}

} // namespace

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t* data, std::size_t size) {
    const std::string_view text = fuzz::asText(data, size);
    // Every reader on every input, so that each sees text meant for the others too.
    for (auto* parse : {parseOmmCsv, parseOmmJson, parseOmmXml, parseOmmKvn}) {
        try {
            check(parse(text));
        } catch (const Error&) {
        }
    }
    (void)detectGpFormat(text);
    try {
        check(parseGpData(text, false));
    } catch (const Error&) {
    }
    return 0;
}
