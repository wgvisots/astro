/**********************************************************************
 * omm_test.cpp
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

// The OMM readers (omm.h). The files in tests/data/celestrak were downloaded from CelesTrak's gp.php on
// 2026-11-28, within a minute of each other, so each holds the same element sets: the ISS (catalog number 25544)
// in all five formats, and the two objects of launch 2026-245 (101228 and 101229, beyond what a TLE can carry,
// so CelesTrak has no TLE for them) in the four OMM formats.

#include <cmath>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

#include "astro/core/angle.h"
#include "astro/core/error.h"
#include "astro/orbit/omm.h"
#include "astro/orbit/sgp4.h"
#include "astro/orbit/tle.h"
#include "test_util.h"

using namespace astro;
using astro::test::dataPath;

namespace {

std::string readFile(const std::string& name) {
    std::ifstream     in(dataPath("celestrak/" + name), std::ios::binary);
    std::stringstream ss;
    ss << in.rdbuf();
    EXPECT_FALSE(ss.str().empty()) << "missing test file " << name;
    return ss.str();
}

// Expects `f` to throw an astro::Error whose message contains each of `parts`.
void expectError(const std::function<void()>& f, const std::vector<std::string>& parts) {
    try {
        f();
        ADD_FAILURE() << "no astro::Error was thrown";
    } catch (const Error& e) {
        for (const std::string& p : parts) {
            EXPECT_NE(std::string(e.what()).find(p), std::string::npos)
                << "expected the message to contain '" << p << "'; it was: " << e.what();
        }
    }
}

// Every field equal, the doubles bit for bit.
void expectSame(const Tle& a, const Tle& b) {
    EXPECT_EQ(a.name, b.name);
    EXPECT_EQ(a.satnum, b.satnum);
    EXPECT_EQ(a.classification, b.classification);
    EXPECT_EQ(a.intlDesignator, b.intlDesignator);
    EXPECT_EQ(a.epoch.jd().jd1, b.epoch.jd().jd1);
    EXPECT_EQ(a.epoch.jd().jd2, b.epoch.jd().jd2);
    EXPECT_EQ(a.epoch.scale(), b.epoch.scale());
    EXPECT_EQ(a.meanMotionDot, b.meanMotionDot);
    EXPECT_EQ(a.meanMotionDdot, b.meanMotionDdot);
    EXPECT_EQ(a.bstar, b.bstar);
    EXPECT_EQ(a.ephemerisType, b.ephemerisType);
    EXPECT_EQ(a.elementSetNumber, b.elementSetNumber);
    EXPECT_EQ(a.inclination, b.inclination);
    EXPECT_EQ(a.raan, b.raan);
    EXPECT_EQ(a.eccentricity, b.eccentricity);
    EXPECT_EQ(a.argPerigee, b.argPerigee);
    EXPECT_EQ(a.meanAnomaly, b.meanAnomaly);
    EXPECT_EQ(a.meanMotion, b.meanMotion);
    EXPECT_EQ(a.revolutionNumber, b.revolutionNumber);
}

// One CSV element set with the given value in place of the one of `key` ("" leaves the cell blank), the header
// in CelesTrak's order.
std::string csvWith(const std::string& key, const std::string& value) {
    // clang-format off
    const std::vector<std::pair<std::string, std::string>> fields = {
        {"OBJECT_NAME",         "ISS (ZARYA)"               },
        {"OBJECT_ID",           "1998-067A"                 },
        {"EPOCH",               "2026-11-28T00:58:03.424224"},
        {"MEAN_MOTION",         "15.49639368"               },
        {"ECCENTRICITY",        ".00073952"                 },
        {"INCLINATION",         "51.6312"                   },
        {"RA_OF_ASC_NODE",      "209.2135"                  },
        {"ARG_OF_PERICENTER",   "72.8625"                   },
        {"MEAN_ANOMALY",        "287.3173"                  },
        {"EPHEMERIS_TYPE",      "0"                         },
        {"CLASSIFICATION_TYPE", "U"                         },
        {"NORAD_CAT_ID",        "25544"                     },
        {"ELEMENT_SET_NO",      "999"                       },
        {"REV_AT_EPOCH",        "59715"                     },
        {"BSTAR",               ".90937955E-4"              },
        {"MEAN_MOTION_DOT",     ".4674E-4"                  },
        {"MEAN_MOTION_DDOT",    "0"                         },
    };
    // clang-format on
    std::string header, row;
    for (const auto& [k, v] : fields) {
        header += (header.empty() ? "" : ",") + k;
        row    += (row.empty() && k == fields.front().first ? "" : ",") + (k == key ? value : v);
    }
    return header + "\n" + row + "\n";
}

// csvWith(key, value), read.
Tle csvSet(const std::string& key, const std::string& value) {
    const std::vector<Tle> sets = parseOmmCsv(csvWith(key, value));
    EXPECT_EQ(sets.size(), 1u);
    return sets.at(0);
}

// A minimal OMM in XML with `extra` inside tleParameters.
std::string ommXml(const std::string& name, const std::string& extra = "") {
    return "<omm id=\"CCSDS_OMM_VERS\" version=\"2.0\"><header/><body><segment><metadata><OBJECT_NAME>" + name
         + "</OBJECT_NAME></metadata><data><meanElements><EPOCH>2026-11-28T00:58:03.424224</EPOCH>"
           "<MEAN_MOTION>15.49639368</MEAN_MOTION><ECCENTRICITY>.00073952</ECCENTRICITY>"
           "<INCLINATION>51.6312</INCLINATION><RA_OF_ASC_NODE>209.2135</RA_OF_ASC_NODE>"
           "<ARG_OF_PERICENTER>72.8625</ARG_OF_PERICENTER><MEAN_ANOMALY>287.3173</MEAN_ANOMALY></meanElements>"
           "<tleParameters><NORAD_CAT_ID>25544</NORAD_CAT_ID><BSTAR>.90937955E-4</BSTAR>"
           "<MEAN_MOTION_DOT>.4674E-4</MEAN_MOTION_DOT><MEAN_MOTION_DDOT>0</MEAN_MOTION_DDOT>"
         + extra + "</tleParameters></data></segment></body></omm>";
}

// A minimal JSON element set whose OBJECT_NAME member is `nameValue` (JSON text), with `extra` members after it.
std::string ommJson(const std::string& nameValue, const std::string& extra = "") {
    return R"({"OBJECT_NAME":)" + nameValue + extra
         + R"(,"EPOCH":"2026-11-28T00:58:03.424224","MEAN_MOTION":15.49639368,"ECCENTRICITY":0.00073952,)"
           R"("INCLINATION":51.6312,"RA_OF_ASC_NODE":209.2135,"ARG_OF_PERICENTER":72.8625,)"
           R"("MEAN_ANOMALY":287.3173,"NORAD_CAT_ID":25544,"BSTAR":9.0937955e-5,"MEAN_MOTION_DOT":4.674e-5,)"
           R"("MEAN_MOTION_DDOT":0})";
}

} // namespace

// ---------------------------------------------------------------------------------------------------------------
// The CelesTrak files
// ---------------------------------------------------------------------------------------------------------------

TEST(Omm, AllFourFormatsGiveTheSameElementSets) {
    for (const std::string stem : {"iss", "2026-245"}) {
        SCOPED_TRACE(stem);
        const std::vector<Tle> csv  = parseOmmCsv(readFile(stem + ".csv"));
        const std::vector<Tle> json = parseOmmJson(readFile(stem + ".json"));
        const std::vector<Tle> xml  = parseOmmXml(readFile(stem + ".xml"));
        const std::vector<Tle> kvn  = parseOmmKvn(readFile(stem + ".kvn"));
        ASSERT_EQ(csv.size(), stem == "iss" ? 1u : 2u);
        ASSERT_EQ(json.size(), csv.size());
        ASSERT_EQ(xml.size(), csv.size());
        ASSERT_EQ(kvn.size(), csv.size());
        for (std::size_t i = 0; i < csv.size(); ++i) {
            expectSame(csv[i], json[i]);
            expectSame(csv[i], xml[i]);
            expectSame(csv[i], kvn[i]);
        }
    }
}

TEST(Omm, ReadsEveryFieldOfTheIss) {
    const Tle t = parseOmmCsv(readFile("iss.csv")).at(0);
    EXPECT_EQ(t.name, "ISS (ZARYA)");
    EXPECT_EQ(t.intlDesignator, "98067A");
    EXPECT_EQ(t.epoch.scale(), TimeScale::UTC);
    EXPECT_EQ(t.epoch.iso8601(6), "2026-11-28T00:58:03.424224Z");
    EXPECT_EQ(t.meanMotion, 15.49639368);
    EXPECT_EQ(t.eccentricity, 0.00073952);
    EXPECT_EQ(t.inclination, degToRad(51.6312));
    EXPECT_EQ(t.raan, degToRad(209.2135));
    EXPECT_EQ(t.argPerigee, degToRad(72.8625));
    EXPECT_EQ(t.meanAnomaly, degToRad(287.3173));
    EXPECT_EQ(t.ephemerisType, 0);
    EXPECT_EQ(t.classification, 'U');
    EXPECT_EQ(t.satnum, 25544);
    EXPECT_EQ(t.elementSetNumber, 999);
    EXPECT_EQ(t.revolutionNumber, 59715);
    EXPECT_EQ(t.bstar, 0.90937955e-4);
    EXPECT_EQ(t.meanMotionDot, 0.4674e-4);
    EXPECT_EQ(t.meanMotionDdot, 0.0);
}

// The OMM values are the TLE's with more digits. Each field agrees to the resolution of its TLE column, the epoch
// to a microsecond (the last digit CelesTrak writes), and SGP4 a day later to well under a metre.
TEST(Omm, AgreesWithTheTleOfTheSameSet) {
    const Tle tle = Tle::parseMany(readFile("iss.tle")).at(0);
    const Tle omm = parseOmmCsv(readFile("iss.csv")).at(0);
    EXPECT_EQ(omm.name, tle.name);
    EXPECT_EQ(omm.satnum, tle.satnum);
    EXPECT_EQ(omm.intlDesignator, tle.intlDesignator);
    EXPECT_EQ(omm.elementSetNumber, tle.elementSetNumber);
    EXPECT_EQ(omm.revolutionNumber, tle.revolutionNumber);
    EXPECT_NEAR(omm.epoch - tle.epoch, 0.0, 1e-6);
    EXPECT_EQ(omm.inclination, tle.inclination);
    EXPECT_EQ(omm.meanMotion, tle.meanMotion);
    EXPECT_NEAR(omm.eccentricity, tle.eccentricity, 0.5e-7);
    EXPECT_NEAR(omm.bstar, tle.bstar, 0.5e-9);
    EXPECT_NEAR(omm.meanMotionDot, tle.meanMotionDot, 0.5e-8);

    const StateVector a = Sgp4(tle).propagate(86400.0);
    const StateVector b = Sgp4(omm).propagate(86400.0);
    EXPECT_LT(norm(a.r - b.r), 1.0); // m
}

// The point of the formats: catalog numbers above 99999. They propagate, and the TLE writer gives them as
// Alpha-5, which Tle::parse reads back to the same number.
TEST(Omm, SixDigitCatalogNumbers) {
    const std::vector<Tle> sets = parseOmmJson(readFile("2026-245.json"));
    ASSERT_EQ(sets.size(), 2u);
    EXPECT_EQ(sets[0].satnum, 101228);
    EXPECT_EQ(sets[0].name, "NVS-03 (IRNSS-1L)");
    EXPECT_EQ(sets[0].intlDesignator, "26245A");
    EXPECT_EQ(sets[1].satnum, 101229);
    EXPECT_EQ(sets[1].name, "GSLV R/B");
    for (const Tle& t : sets) {
        const Sgp4 sgp4(t);
        EXPECT_TRUE(sgp4.isDeepSpace());
        const auto [state, status] = sgp4.tryPropagate(86400.0);
        EXPECT_EQ(status, Sgp4Status::Ok);
        const std::string l1 = t.line1();
        EXPECT_EQ(l1.substr(2, 5), encodeAlpha5(t.satnum));
        EXPECT_EQ(Tle::parse(l1, t.line2()).satnum, t.satnum);
    }
}

TEST(Omm, DetectsEachFormat) {
    EXPECT_EQ(detectGpFormat(readFile("iss.tle")), GpFormat::Tle);
    EXPECT_EQ(detectGpFormat(readFile("iss.csv")), GpFormat::Csv);
    EXPECT_EQ(detectGpFormat(readFile("iss.json")), GpFormat::Json);
    EXPECT_EQ(detectGpFormat(readFile("iss.xml")), GpFormat::Xml);
    EXPECT_EQ(detectGpFormat(readFile("iss.kvn")), GpFormat::Kvn);
    EXPECT_EQ(detectGpFormat(""), GpFormat::Tle);
    EXPECT_EQ(detectGpFormat("\xEF\xBB\xBF  \n {\"NORAD_CAT_ID\":1}"), GpFormat::Json);
    EXPECT_EQ(detectGpFormat("CCSDS_OMM_VERS=3.0\n"), GpFormat::Kvn);
    EXPECT_EQ(detectGpFormat("CCSDS_OMM_VERSION = 3.0\n"), GpFormat::Tle);
    // Space-Track's CSV quotes its header.
    EXPECT_EQ(detectGpFormat("\"CCSDS_OMM_VERS\",\"NORAD_CAT_ID\"\n"), GpFormat::Csv);
    // A name line with a comma is not a header.
    EXPECT_EQ(detectGpFormat("FOO, BAR\n1 ...\n"), GpFormat::Tle);
}

TEST(Omm, ParseGpDataUsesTheDetectedFormat) {
    const Tle iss = parseOmmCsv(readFile("iss.csv")).at(0);
    for (const char* ext : {"csv", "json", "xml", "kvn"}) {
        SCOPED_TRACE(ext);
        const std::vector<Tle> sets = parseGpData(readFile(std::string("iss.") + ext));
        ASSERT_EQ(sets.size(), 1u);
        expectSame(sets[0], iss);
    }
    const std::vector<Tle> tle = parseGpData(readFile("iss.tle"));
    ASSERT_EQ(tle.size(), 1u);
    expectSame(tle[0], Tle::parseMany(readFile("iss.tle")).at(0));
    EXPECT_TRUE(parseGpData("").empty());
    // What CelesTrak sends in place of data is neither OMM nor TLE text: it throws, quoting it.
    expectError([] { (void)parseGpData("No GP data found"); }, {"'No GP data found' is not an element set"});
}

TEST(Omm, GpFormatPrintsItsName) {
    std::ostringstream os;
    os << GpFormat::Kvn << ' ' << static_cast<GpFormat>(42);
    EXPECT_EQ(os.str(), "GpFormat::Kvn GpFormat::INVALID_VALUE");
}

// ---------------------------------------------------------------------------------------------------------------
// The rules common to the four formats (through CSV)
// ---------------------------------------------------------------------------------------------------------------

TEST(Omm, OptionalKeywordsHaveDefaults) {
    for (const char* key :
         {"OBJECT_NAME", "OBJECT_ID", "EPHEMERIS_TYPE", "CLASSIFICATION_TYPE", "ELEMENT_SET_NO", "REV_AT_EPOCH"}) {
        SCOPED_TRACE(key);
        const Tle t = csvSet(key, "");
        if (std::string(key) == "OBJECT_NAME") {
            EXPECT_EQ(t.name, "");
        } else if (std::string(key) == "OBJECT_ID") {
            EXPECT_EQ(t.intlDesignator, "");
        } else if (std::string(key) == "EPHEMERIS_TYPE") {
            EXPECT_EQ(t.ephemerisType, 0);
        } else if (std::string(key) == "CLASSIFICATION_TYPE") {
            EXPECT_EQ(t.classification, 'U');
        } else if (std::string(key) == "ELEMENT_SET_NO") {
            EXPECT_EQ(t.elementSetNumber, 0);
        } else {
            EXPECT_EQ(t.revolutionNumber, 0);
        }
    }
}

TEST(Omm, RequiredKeywordsThrowWhenAbsent) {
    for (const char* key : {"EPOCH",
                            "MEAN_MOTION",
                            "ECCENTRICITY",
                            "INCLINATION",
                            "RA_OF_ASC_NODE",
                            "ARG_OF_PERICENTER",
                            "MEAN_ANOMALY",
                            "NORAD_CAT_ID",
                            "BSTAR",
                            "MEAN_MOTION_DOT",
                            "MEAN_MOTION_DDOT"}) {
        SCOPED_TRACE(key);
        expectError([&] { (void)csvSet(key, ""); }, {"parseOmmCsv: element set 1 (line 2)", std::string("no ") + key});
    }
}

TEST(Omm, ReadsNumbersWithExponentsAndSigns) {
    // clang-format off
    const std::vector<std::pair<std::string, double>> cases = {
        {".90937955E-4",   0.90937955e-4},
        {"9.0937955e-5",   0.90937955e-4},
        {"+.5",            0.5          },
        {"-.272E-5",      -0.272e-5     },
        {"5.",             5.0          },
        {"1E+2",           100.0        },
        {"  0.25  ",       0.25         },
    };
    // clang-format on
    for (const auto& [text, value] : cases) {
        SCOPED_TRACE(text);
        EXPECT_EQ(csvSet("BSTAR", text).bstar, value);
    }
}

TEST(Omm, RefusesTextThatIsNotADecimalNumber) {
    for (const char* text :
         {"nan", "inf", "-inf", "0x1p3", "1e", "1e+", ".", "-", "1.2.3", "1,5", "1e999", "1 2", "++1", "e5"}) {
        SCOPED_TRACE(text);
        expectError([&] { (void)csvSet("MEAN_MOTION", std::string("\"") + text + "\""); }, {"MEAN_MOTION", text});
    }
}

TEST(Omm, WholeNumbersAreDigitsOnly) {
    EXPECT_EQ(csvSet("NORAD_CAT_ID", "999999999").satnum, 999999999);
    EXPECT_EQ(csvSet("NORAD_CAT_ID", "00005").satnum, 5);
    for (const char* text : {"1234567890", "-5", "+5", "5.0", "5e2", "A0001", "0x10"}) {
        SCOPED_TRACE(text);
        expectError([&] { (void)csvSet("NORAD_CAT_ID", text); }, {"NORAD_CAT_ID", text});
    }
}

TEST(Omm, Epoch) {
    // The ordinal form and a 'Z' name the same instant as the calendar form.
    const Time t = csvSet("EPOCH", "2026-11-28T00:58:03.424224").epoch;
    EXPECT_EQ(csvSet("EPOCH", "2026-332T00:58:03.424224").epoch - t, 0.0);
    EXPECT_EQ(csvSet("EPOCH", "2026-11-28T00:58:03.424224Z").epoch - t, 0.0);
    // CelesTrak writes the epoch as the day fraction of the TLE times 86400 s; on a day that ends with a leap
    // second it is the same instant as Tle::parse reads from the TLE (its 16366.50000000 is noon).
    const Tle leap = csvSet("EPOCH", "2016-12-31T12:00:00");
    EXPECT_EQ(leap.epoch.iso8601(3), "2016-12-31T12:00:00.000Z");
    EXPECT_EQ(leap.line1().substr(18, 14), "16366.50000000");
    // No offset, no time scale, no date without a time.
    for (const char* text : {"2026-11-28T00:58:03+01:00",
                             "2026-11-28T00:58:03-01:00",
                             "2026-11-28 00:58:03",
                             "2026-11-28T00:58:03 TT",
                             "2026-11-28",
                             "2026-11-28T",
                             "T00:58:03"}) {
        SCOPED_TRACE(text);
        expectError([&] { (void)csvSet("EPOCH", text); }, {"EPOCH", text, "UTC"});
    }
    // A date that does not exist is refused by the time module, whose message is kept.
    expectError([] { (void)csvSet("EPOCH", "2026-02-30T00:00:00"); }, {"EPOCH", "cannot be read", "invalid date"});
    expectError([] { (void)csvSet("EPOCH", "1957-10-04T19:28:34"); }, {"EPOCH", "1957"});
}

TEST(Omm, InternationalDesignator) {
    EXPECT_EQ(csvSet("OBJECT_ID", "1998-067A").intlDesignator, "98067A");
    EXPECT_EQ(csvSet("OBJECT_ID", "2026-245ABC").intlDesignator, "26245ABC");
    // Anything that is not a COSPAR designator is kept as it is.
    for (const char* text : {"UNKNOWN", "98067A", "1998-067", "1998-067ABCD", "1998-067a", "1998_067A"}) {
        EXPECT_EQ(csvSet("OBJECT_ID", text).intlDesignator, text);
    }
}

TEST(Omm, Classification) {
    EXPECT_EQ(csvSet("CLASSIFICATION_TYPE", "C").classification, 'C');
    expectError([] { (void)csvSet("CLASSIFICATION_TYPE", "UC"); }, {"CLASSIFICATION_TYPE", "UC"});
}

TEST(Omm, MetadataIsCheckedWhenPresent) {
    const std::string kvn = readFile("iss.kvn");
    // clang-format off
    const std::vector<std::pair<std::string, std::string>> bad = {
        {"CENTER_NAME    = EARTH",              "CENTER_NAME    = MOON"     },
        {"REF_FRAME      = TEME",               "REF_FRAME      = GCRF"     },
        {"TIME_SYSTEM    = UTC",                "TIME_SYSTEM    = TAI"      },
        {"MEAN_ELEMENT_THEORY = SGP/SGP4",      "MEAN_ELEMENT_THEORY = SGP4-XP"},
        {"MEAN_ELEMENT_THEORY = SGP/SGP4",      "MEAN_ELEMENT_THEORY = DSST"},
    };
    // clang-format on
    for (const auto& [from, to] : bad) {
        SCOPED_TRACE(to);
        std::string text = kvn;
        ASSERT_NE(text.find(from), std::string::npos);
        text.replace(text.find(from), from.size(), to);
        const std::string key   = to.substr(0, to.find(' '));
        const std::string value = to.substr(to.rfind(' ') + 1);
        expectError([&] { (void)parseOmmKvn(text); }, {"parseOmmKvn: element set 1 (line 1)", key, value});
    }
    std::string sgp4 = kvn;
    sgp4.replace(sgp4.find("SGP/SGP4"), 8, "SGP4");
    EXPECT_EQ(parseOmmKvn(sgp4).size(), 1u);
}

TEST(Omm, KeywordGivenTwiceThrowsAndUnknownOnesAreIgnored) {
    const std::string csv = csvWith("", "");
    const std::string twice =
        csv.substr(0, csv.find('\n')) + ",BSTAR" + csv.substr(csv.find('\n'), csv.size() - csv.find('\n') - 1) + ",0\n";
    expectError([&] { (void)parseOmmCsv(twice); }, {"parseOmmCsv: line 1", "BSTAR twice"});
    const std::string extra = csv.substr(0, csv.find('\n')) + ",TLE_LINE1,DECAY_DATE,USER_DEFINED_X"
                            + csv.substr(csv.find('\n'), csv.size() - csv.find('\n') - 1) + ",\"1 25544U\",,x\n";
    expectSame(parseOmmCsv(extra).at(0), parseOmmCsv(csv).at(0));
    // A table keyword given twice in one KVN set.
    std::string kvn = readFile("iss.kvn");
    kvn.insert(kvn.find("BSTAR"), "BSTAR = 0\n");
    expectError([&] { (void)parseOmmKvn(kvn); }, {"parseOmmKvn: element set 1", "BSTAR is given twice"});
}

// ---------------------------------------------------------------------------------------------------------------
// CSV
// ---------------------------------------------------------------------------------------------------------------

TEST(OmmCsv, QuotedFields) {
    // The raw strings are named outside the EXPECT macros: MSVC's traditional preprocessor reads escapes such as
    // \u inside a raw string that is a macro argument.
    const std::string quotedName = R"("FOO, ""BAR""")";
    const std::string plainName  = R"(FOO, "BAR")";
    EXPECT_EQ(csvSet("OBJECT_NAME", quotedName).name, plainName);
    EXPECT_EQ(csvSet("OBJECT_NAME", "\"two\nlines\"").name, "two\nlines");
    EXPECT_EQ(csvSet("OBJECT_NAME", "  padded  ").name, "padded");
    // Space-Track's CSV quotes every field, header included.
    std::string quoted;
    for (const std::string& line : {csvWith("", "").substr(0, csvWith("", "").find('\n')),
                                    csvWith("", "").substr(csvWith("", "").find('\n') + 1)}) {
        std::string out = "\"";
        for (const char c : line) {
            out += c == ',' ? std::string("\",\"") : c == '\n' ? std::string() : std::string(1, c);
        }
        quoted += out + "\"\r\n";
    }
    expectSame(parseOmmCsv(quoted).at(0), parseOmmCsv(csvWith("", "")).at(0));
}

TEST(OmmCsv, LayoutErrorsNameTheLine) {
    const std::string csv = csvWith("", "");
    expectError([&] { (void)parseOmmCsv(csv + "a,b\n"); }, {"parseOmmCsv: line 3", "2 fields; the header has 17"});
    expectError([&] { (void)parseOmmCsv(csv + "\n\n\"open"); }, {"parseOmmCsv: line 5", "not closed"});
    expectError([&] { (void)parseOmmCsv(csvWith("OBJECT_NAME", "\"A\"B")); }, {"line 2", "after the closing quote"});
    expectError([&] { (void)parseOmmCsv(csvWith("OBJECT_NAME", "A\"B")); }, {"line 2", "quote inside a field"});
    // The line of a set is where its row starts, after a field with a line break.
    const std::string two = csvWith("OBJECT_NAME", "\"a\nb\"") + csv.substr(csv.find('\n') + 1);
    std::string       bad = two;
    bad.replace(bad.rfind("25544"), 5, "x");
    expectError([&] { (void)parseOmmCsv(bad); }, {"element set 2 (line 4)", "NORAD_CAT_ID 'x'"});
}

TEST(OmmCsv, BlankLinesByteOrderMarkAndNoRows) {
    EXPECT_TRUE(parseOmmCsv("").empty());
    EXPECT_TRUE(parseOmmCsv("\n  \r\n").empty());
    EXPECT_TRUE(parseOmmCsv(csvWith("", "").substr(0, csvWith("", "").find('\n') + 1)).empty());
    const std::string csv = "\xEF\xBB\xBF\r\n" + csvWith("", "") + "\r\n\r\n";
    expectSame(parseOmmCsv(csv).at(0), parseOmmCsv(csvWith("", "")).at(0));
    EXPECT_EQ(parseOmmCsv(csv).size(), 1u);
}

// ---------------------------------------------------------------------------------------------------------------
// JSON
// ---------------------------------------------------------------------------------------------------------------

TEST(OmmJson, SingleObjectEmptyArrayAndStrings) {
    const Tle iss      = parseOmmCsv(csvWith("", "")).at(0);
    Tle       a        = parseOmmJson(ommJson(R"j("ISS (ZARYA)")j")).at(0);
    a.intlDesignator   = iss.intlDesignator;
    a.elementSetNumber = iss.elementSetNumber;
    a.revolutionNumber = iss.revolutionNumber;
    expectSame(a, iss);
    EXPECT_TRUE(parseOmmJson("[]").empty());
    EXPECT_TRUE(parseOmmJson(" [ \n ] ").empty());
    // Space-Track writes every value as a string.
    const std::string spaceTrack =
        R"([{"NORAD_CAT_ID":"25544","EPOCH":"2026-11-28T00:58:03.424224","MEAN_MOTION":"15.49639368",)"
        R"("ECCENTRICITY":"0.00073952","INCLINATION":"51.6312","RA_OF_ASC_NODE":"209.2135",)"
        R"("ARG_OF_PERICENTER":"72.8625","MEAN_ANOMALY":"287.3173","BSTAR":"0.000090937955",)"
        R"("MEAN_MOTION_DOT":"0.00004674","MEAN_MOTION_DDOT":"0","DECAY_DATE":null,)"
        R"j("OBJECT_NAME":"ISS (ZARYA)"}])j";
    const Tle b = parseOmmJson(spaceTrack).at(0);
    EXPECT_EQ(b.satnum, 25544);
    EXPECT_EQ(b.bstar, iss.bstar);
    EXPECT_EQ(b.meanMotion, iss.meanMotion);
}

TEST(OmmJson, NullIsAbsentAndEscapesAreDecoded) {
    EXPECT_EQ(parseOmmJson(ommJson("null")).at(0).name, "");
    // Named outside the EXPECT macros, for MSVC (see OmmCsv.QuotedFields).
    const std::string escapes = R"("a\"b\\c\/d\te")";
    const std::string unicode = R"("caf\u00e9 \u20AC \ud83d\ude80")";
    EXPECT_EQ(parseOmmJson(ommJson(escapes)).at(0).name, "a\"b\\c/d\te");
    EXPECT_EQ(parseOmmJson(ommJson(unicode)).at(0).name, "caf\xC3\xA9 \xE2\x82\xAC \xF0\x9F\x9A\x80");
    expectError([] { (void)parseOmmJson(ommJson("null", R"(,"BSTAR":null)")); }, {"BSTAR is given twice"});
}

TEST(OmmJson, NestedValuesOfIgnoredKeywordsAreSkipped) {
    const std::string nested = R"(,"X":{"a":[1,2,{"b":null}],"c":"]}"},"Y":[],"Z":{})";
    const std::string name   = R"("N")";
    EXPECT_EQ(parseOmmJson(ommJson(name, nested)).at(0).name, "N");
    expectError([] { (void)parseOmmJson(ommJson(R"(["N"])")); }, {"OBJECT_NAME is an array or an object"});
    std::string deep = ",\"X\":";
    for (int i = 0; i < 70; ++i) {
        deep += "[";
    }
    expectError([&] { (void)parseOmmJson(ommJson("null", deep)); }, {"nested deeper than 64"});
    std::string ok = ",\"X\":";
    for (int i = 0; i < 62; ++i) {
        ok += "[";
    }
    for (int i = 0; i < 62; ++i) {
        ok += "]";
    }
    EXPECT_EQ(parseOmmJson("[" + ommJson("null", ok) + "]").size(), 1u);
}

TEST(OmmJson, MalformedTextNamesTheLine) {
    // clang-format off
    const std::vector<std::pair<std::string, std::string>> cases = {
        {"",                          "no JSON value"                              },
        {"42",                        "not an array or an object"                  },
        {"[1]",                       "not an object"                              },
        {"[{},]",                     "not an object"                              },
        {"[{}\n\n{}]",                "line 3: expected ',' or ']'"                },
        {"{\"a\" 1}",                 "expected ':'"                               },
        {"{\"a\":1,}",                "expected a string as the key"               },
        {"{\"a\":\"x}",               "string is not closed"                       },
        {"{\"a\":\"x\ny\"}",          "control character"                          },
        {"{\"a\":\"\\q\"}",           "unknown escape"                             },
        {"{\"a\":\"\\u12\"}",         "four hexadecimal digits"                    },
        {"{\"a\":\"\\udc00\"}",       "second half of a surrogate pair"            },
        {"{\"a\":\"\\ud800x\"}",      "first half of a surrogate pair"             },
        {"{\"a\":01}",                "expected ',' or '}'"                        },
        {"{\"a\":1.}",                "no digits after its decimal point"          },
        {"{\"a\":1e}",                "no digits in its exponent"                  },
        {"{\"a\":.5}",                "expected a value"                           },
        {"{\"a\":tru}",               "expected a value"                           },
        {"{\"a\":",                   "the text ends where a value should be"      },
        {"{} {}",                     "text after the end"                         },
    };
    // clang-format on
    for (const auto& [text, what] : cases) {
        SCOPED_TRACE(text);
        expectError([&] { (void)parseOmmJson(text); }, {"parseOmmJson: line", what});
    }
    // An element set's errors name its line.
    expectError(
        [] { (void)parseOmmJson("[\n" + ommJson("null") + ",\n" + ommJson("null", R"(,"NORAD_CAT_ID":1)") + "]"); },
        {"parseOmmJson: element set 2 (line 3)", "NORAD_CAT_ID is given twice"});
}

// ---------------------------------------------------------------------------------------------------------------
// XML
// ---------------------------------------------------------------------------------------------------------------

TEST(OmmXml, SingleOmmEntitiesCdataAndAttributes) {
    EXPECT_EQ(parseOmmXml(ommXml("ISS")).at(0).name, "ISS");
    EXPECT_EQ(parseOmmXml(ommXml("A &amp; B &lt;&gt; &quot;&apos; &#233;&#xE9;")).at(0).name,
              "A & B <> \"' \xC3\xA9\xC3\xA9");
    EXPECT_EQ(parseOmmXml(ommXml("<![CDATA[a<b&c]]>")).at(0).name, "a<b&c");
    EXPECT_EQ(parseOmmXml(ommXml("a<!-- comment -->b<?pi x?>c")).at(0).name, "abc");
    EXPECT_EQ(
        parseOmmXml(ommXml("x", "<USER_DEFINED parameter=\"A>B\">1</USER_DEFINED><COMMENT/><COMMENT/>")).at(0).name,
        "x");
    // A namespace prefix, attributes with either quote and a pretty-printed layout.
    const std::string pretty =
        "<?xml version='1.0'?>\n<n:ndm xmlns:n='urn:x'>\n  <n:omm version = '2.0' >\n"
        "    <body>\n      <segment>\n        <metadata>\n"
        "          <OBJECT_NAME>  ISS  </OBJECT_NAME>\n        </metadata>\n"
        + ommXml("").substr(ommXml("").find("<data>"), ommXml("").find("</segment>") - ommXml("").find("<data>"))
        + "\n      </segment>\n    </body>\n  </n:omm>\n</n:ndm>\n";
    EXPECT_EQ(parseOmmXml(pretty).at(0).name, "ISS");
    EXPECT_TRUE(parseOmmXml("<ndm/>").empty());
    EXPECT_TRUE(parseOmmXml("<ndm><opm/></ndm>").empty());
    // A keyword inside an ignored block is not read: here a second NORAD_CAT_ID.
    EXPECT_EQ(parseOmmXml(ommXml("x", "<other><NORAD_CAT_ID>1</NORAD_CAT_ID></other>")).at(0).satnum, 25544);
}

TEST(OmmXml, MalformedTextNamesTheLine) {
    // clang-format off
    const std::vector<std::pair<std::string, std::string>> cases = {
        {"",                                        "no root element"                       },
        {"just text",                               "text outside the root element"         },
        {"<omm>",                                   "<omm> is not closed"                   },
        {"<omm></ndm>",                             "</ndm> does not match <omm>"           },
        {"<a/></a>",                                "does not match any open element"       },
        {"<a/><b/>",                                "a second root element"                 },
        {"<a/>x",                                   "text outside the root element"         },
        {"<a>&nbsp;</a>",                           "unknown entity '&nbsp;'"               },
        {"<a>&#0;</a>",                             "bad character reference"               },
        {"<a>&#xD800;</a>",                         "bad character reference"               },
        {"<a>&#x110000;</a>",                       "bad character reference"               },
        {"<a>& b</a>",                              "does not start an entity"              },
        {"<!DOCTYPE a [<!ENTITY x 'y'>]><a/>",      "document type declaration"             },
        {"<a b></a>",                               "expected '=' after an attribute name"  },
        {"<a b=c></a>",                             "not in quotes"                         },
        {"<a b='c></a>",                            "attribute value is not closed"         },
        {"<a b='<'></a>",                           "'<' inside an attribute value"         },
        {"<a b='1'c='2'/>",                         "expected a blank"                      },
        {"<a",                                      "start tag is not closed"               },
        {"< a/>",                                   "expected an element or attribute name" },
        {"<a><!-- x </a>",                          "comment is not closed"                 },
        {"<a><![CDATA[ x </a>",                     "CDATA section is not closed"           },
        {"<?xml version='1.0'",                     "processing instruction is not closed"  },
        {"<opm/>",                                  "neither <ndm> nor <omm>"               },
        {"<omm/>",                                  "exactly one body/segment"              },
        {"<omm><body/><body/></omm>",               "exactly one body/segment"              },
        {"<ndm>\n\n<omm><body/></omm></ndm>",       "line 3: an <omm> without"              },
    };
    // clang-format on
    for (const auto& [text, what] : cases) {
        SCOPED_TRACE(text);
        expectError([&] { (void)parseOmmXml(text); }, {"parseOmmXml: line", what});
    }
    std::string deep;
    for (int i = 0; i < 65; ++i) {
        deep += "<a>";
    }
    expectError([&] { (void)parseOmmXml(deep); }, {"nested deeper than 64"});
    expectError([] { (void)parseOmmXml("<ndm>\n" + ommXml("a") + "\n" + ommXml("b", "<BSTAR>1</BSTAR>") + "</ndm>"); },
                {"parseOmmXml: element set 2 (line 3)", "BSTAR is given twice"});
}

// ---------------------------------------------------------------------------------------------------------------
// KVN
// ---------------------------------------------------------------------------------------------------------------

TEST(OmmKvn, CommentsUnitsAndBlankLines) {
    std::string kvn = readFile("iss.kvn");
    kvn.insert(0, "\n\nCOMMENT before the first keyword\n");
    kvn.replace(kvn.find("15.49639368"), 11, "15.49639368 [rev/day]");
    kvn.insert(kvn.find("EPOCH"), "COMMENT a comment\nCOMMENT\n");
    expectSame(parseOmmKvn(kvn).at(0), parseOmmKvn(readFile("iss.kvn")).at(0));
    // Brackets at the end of a name are part of it, not a unit.
    std::string named = readFile("iss.kvn");
    named.replace(named.find("ISS (ZARYA)"), 11, "COSMOS 2433 [GLONASS-M]");
    EXPECT_EQ(parseOmmKvn(named).at(0).name, "COSMOS 2433 [GLONASS-M]");
    EXPECT_TRUE(parseOmmKvn("").empty());
    EXPECT_TRUE(parseOmmKvn("\r\n  \nCOMMENT x\n").empty());
}

TEST(OmmKvn, LayoutErrorsNameTheLine) {
    expectError([] { (void)parseOmmKvn("\nOBJECT_NAME = X\nCCSDS_OMM_VERS = 2.0\n"); },
                {"parseOmmKvn: line 2", "OBJECT_NAME before the first CCSDS_OMM_VERS"});
    expectError([] { (void)parseOmmKvn("CCSDS_OMM_VERS = 2.0\nOBJECT_NAME X\n"); },
                {"parseOmmKvn: line 2", "not a 'KEYWORD = value' line"});
    expectError([] { (void)parseOmmKvn("CCSDS_OMM_VERS = 2.0\n = X\n"); }, {"parseOmmKvn: line 2", "no keyword"});
    expectError([&] { (void)parseOmmKvn(readFile("2026-245.kvn") + "CCSDS_OMM_VERS = 2.0\n"); },
                {"parseOmmKvn: element set 3 (line 57)", "no EPOCH"});
}
