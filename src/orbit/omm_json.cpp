/**********************************************************************
 * omm_json.cpp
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

// The JSON reader of parseOmmJson (omm.h): RFC 8259, of which it keeps what an element set needs. Every value of
// an object becomes text in an OmmRecord: a string unescaped, a number as it is written, true and false as those
// words, null as empty text (absent). Arrays and objects are checked and skipped.

#include <cstdint>
#include <string>

#include "omm_detail.h"

namespace astro::detail {

namespace {

constexpr const char* kJson     = "parseOmmJson";
constexpr int         kMaxDepth = 64;

class JsonReader {
public:
    explicit JsonReader(std::string_view text)
        : s_(text) {}

    std::vector<OmmRecord> read() {
        std::vector<OmmRecord> records;
        skipBlanks();
        if (at('[')) {
            ++i_;
            skipBlanks();
            if (at(']')) {
                ++i_;
            } else {
                while (true) {
                    if (!at('{')) {
                        fail("an element of the top-level array is not an object");
                    }
                    records.push_back(object(2));
                    skipBlanks();
                    if (at(',')) {
                        ++i_;
                        skipBlanks();
                        continue;
                    }
                    expect(']', "',' or ']' after an element of the array");
                    break;
                }
            }
        } else if (at('{')) {
            records.push_back(object(1));
        } else {
            fail(i_ == s_.size() ? "no JSON value" : "the top level is not an array or an object");
        }
        skipBlanks();
        if (i_ != s_.size()) {
            fail("text after the end of the JSON value");
        }
        return records;
    }

private:
    std::string_view s_;
    std::size_t      i_{0};
    std::size_t      line_{1};

    [[nodiscard]] bool at(char c) const { return i_ < s_.size() && s_[i_] == c; }

    [[noreturn]] void fail(const std::string& what) const { throwAtLine(kJson, line_, what); }

    void expect(char c, const char* what) {
        skipBlanks();
        if (!at(c)) {
            fail(std::string("expected ") + what);
        }
        ++i_;
    }

    // The four blanks of RFC 8259. Only here can a line end, since a string may not hold a raw line break.
    void skipBlanks() {
        while (i_ < s_.size()) {
            const char c = s_[i_];
            if (c == '\n') {
                ++line_;
            } else if (c != ' ' && c != '\t' && c != '\r') {
                return;
            }
            ++i_;
        }
    }

    // An object, the cursor on its '{', as an element set. `depth` counts it among the levels of nesting.
    OmmRecord object(int depth) {
        OmmRecord record{{}, line_};
        ++i_;
        skipBlanks();
        if (at('}')) {
            ++i_;
            return record;
        }
        while (true) {
            skipBlanks();
            if (!at('"')) {
                fail("expected a string as the key of an object member");
            }
            std::string key = string();
            expect(':', "':' after an object key");
            skipBlanks();
            if (at('{') || at('[')) {
                if (isOmmKeyword(key)) {
                    fail("the value of " + key + " is an array or an object");
                }
                skip(depth + 1);
            } else {
                record.fields.emplace_back(std::move(key), scalar());
            }
            skipBlanks();
            if (at(',')) {
                ++i_;
                continue;
            }
            expect('}', "',' or '}' after an object member");
            return record;
        }
    }

    // Any value, checked and thrown away. `depth` is the level it would open if it is an array or object.
    void skip(int depth) {
        if (depth > kMaxDepth) {
            fail("arrays and objects nested deeper than " + std::to_string(kMaxDepth) + " levels");
        }
        skipBlanks();
        const bool isObject = at('{');
        if (!isObject && !at('[')) {
            (void)scalar();
            return;
        }
        const char close = isObject ? '}' : ']';
        ++i_;
        skipBlanks();
        if (at(close)) {
            ++i_;
            return;
        }
        while (true) {
            skipBlanks();
            if (isObject) {
                if (!at('"')) {
                    fail("expected a string as the key of an object member");
                }
                (void)string();
                expect(':', "':' after an object key");
                skipBlanks();
            }
            if (at('{') || at('[')) {
                skip(depth + 1);
            } else {
                (void)scalar();
            }
            skipBlanks();
            if (at(',')) {
                ++i_;
                continue;
            }
            expect(close, isObject ? "',' or '}' after an object member" : "',' or ']' after an array element");
            return;
        }
    }

    // A string, number, true, false or null, as text (null as empty text).
    std::string scalar() {
        if (at('"')) {
            return string();
        }
        for (const std::string_view word : {"true", "false", "null"}) {
            if (s_.substr(i_, word.size()) == word) {
                i_ += word.size();
                return word == "null" ? std::string() : std::string(word);
            }
        }
        return number();
    }

    // A number by the grammar of RFC 8259, returned as it is written.
    std::string number() {
        const std::size_t start  = i_;
        const auto        digits = [this] {
            const std::size_t from = i_;
            while (i_ < s_.size() && s_[i_] >= '0' && s_[i_] <= '9') {
                ++i_;
            }
            return i_ - from;
        };
        if (at('-')) {
            ++i_;
        }
        if (at('0')) {
            ++i_;
        } else if (digits() == 0) {
            fail(i_ == s_.size() ? "the text ends where a value should be" : "expected a value");
        }
        if (at('.')) {
            ++i_;
            if (digits() == 0) {
                fail("a number has no digits after its decimal point");
            }
        }
        if (at('e') || at('E')) {
            ++i_;
            if (at('+') || at('-')) {
                ++i_;
            }
            if (digits() == 0) {
                fail("a number has no digits in its exponent");
            }
        }
        return std::string(s_.substr(start, i_ - start));
    }

    // Four hexadecimal digits of a \u escape.
    std::uint32_t hex4() {
        std::uint32_t v = 0;
        for (int k = 0; k < 4; ++k, ++i_) {
            if (i_ == s_.size()) {
                fail("a \\u escape has fewer than four hexadecimal digits");
            }
            const char c   = s_[i_];
            v            <<= 4;
            if (c >= '0' && c <= '9') {
                v |= static_cast<std::uint32_t>(c - '0');
            } else if (c >= 'a' && c <= 'f') {
                v |= static_cast<std::uint32_t>(c - 'a' + 10);
            } else if (c >= 'A' && c <= 'F') {
                v |= static_cast<std::uint32_t>(c - 'A' + 10);
            } else {
                fail("a \\u escape has fewer than four hexadecimal digits");
            }
        }
        return v;
    }

    static void appendUtf8(std::string& out, std::uint32_t cp) {
        if (cp < 0x80) {
            out += static_cast<char>(cp);
        } else if (cp < 0x800) {
            out += static_cast<char>(0xC0 | (cp >> 6));
            out += static_cast<char>(0x80 | (cp & 0x3F));
        } else if (cp < 0x10000) {
            out += static_cast<char>(0xE0 | (cp >> 12));
            out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
            out += static_cast<char>(0x80 | (cp & 0x3F));
        } else {
            out += static_cast<char>(0xF0 | (cp >> 18));
            out += static_cast<char>(0x80 | ((cp >> 12) & 0x3F));
            out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
            out += static_cast<char>(0x80 | (cp & 0x3F));
        }
    }

    // A string, the cursor on its opening quote, unescaped. Characters below U+0020 must be escaped.
    std::string string() {
        std::string out;
        ++i_;
        while (true) {
            if (i_ == s_.size()) {
                fail("a string is not closed");
            }
            const char c = s_[i_++];
            if (c == '"') {
                return out;
            }
            if (static_cast<unsigned char>(c) < 0x20) {
                fail("a control character (a line break, say) inside a string");
            }
            if (c != '\\') {
                out += c;
                continue;
            }
            if (i_ == s_.size()) {
                fail("a string is not closed");
            }
            switch (s_[i_++]) {
            case '"':  out += '"'; break;
            case '\\': out += '\\'; break;
            case '/':  out += '/'; break;
            case 'b':  out += '\b'; break;
            case 'f':  out += '\f'; break;
            case 'n':  out += '\n'; break;
            case 'r':  out += '\r'; break;
            case 't':  out += '\t'; break;
            case 'u':  {
                std::uint32_t cp = hex4();
                if (cp >= 0xDC00 && cp <= 0xDFFF) {
                    fail("a \\u escape is the second half of a surrogate pair without the first");
                }
                if (cp >= 0xD800 && cp <= 0xDBFF) {
                    if (s_.substr(i_, 2) != "\\u") {
                        fail("a \\u escape is the first half of a surrogate pair without the second");
                    }
                    i_                      += 2;
                    const std::uint32_t low  = hex4();
                    if (low < 0xDC00 || low > 0xDFFF) {
                        fail("a \\u escape is the first half of a surrogate pair without the second");
                    }
                    cp = 0x10000 + ((cp - 0xD800) << 10) + (low - 0xDC00);
                }
                appendUtf8(out, cp);
                break;
            }
            default: fail("an unknown escape in a string");
            }
        }
    }
};

} // namespace

std::vector<OmmRecord> readOmmJson(std::string_view text) {
    return JsonReader(skipByteOrderMark(text)).read();
}

} // namespace astro::detail
