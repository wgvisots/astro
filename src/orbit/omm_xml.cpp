/**********************************************************************
 * omm_xml.cpp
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

// The XML reader of parseOmmXml (omm.h). It takes the part of XML 1.0 that OMM and NDM messages use: elements,
// attributes, character data, CDATA sections, comments, processing instructions (the XML declaration among
// them), the five predefined entities and character references. A document type declaration is refused rather
// than skipped: it can define entities, and this reader expands none but the predefined ones.
//
// The document becomes a tree of elements, each with its name, its text and its children; the element sets are
// then read from the tree.

#include <algorithm>
#include <cstdint>
#include <string>

#include "omm_detail.h"

namespace astro::detail {

namespace {

constexpr const char* kXml      = "parseOmmXml";
constexpr std::size_t kMaxDepth = 64;

struct Element {
    std::string              name;
    std::string              text;     // the character data directly inside it, entities expanded
    std::vector<std::size_t> children; // indices into the tree
    std::size_t              line{0};  // of its start tag
};

bool isNameStart(char c) {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_' || c == ':'
        || static_cast<unsigned char>(c) >= 0x80;
}

bool isNameChar(char c) {
    return isNameStart(c) || (c >= '0' && c <= '9') || c == '-' || c == '.';
}

bool isBlank(char c) {
    return c == ' ' || c == '\t' || c == '\r' || c == '\n';
}

// The name without a namespace prefix: "ndm:omm" is "omm".
std::string_view localName(std::string_view name) {
    const std::size_t colon = name.rfind(':');
    return colon == std::string_view::npos ? name : name.substr(colon + 1);
}

void appendUtf8(std::string& out, std::uint32_t cp) {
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

class XmlReader {
public:
    explicit XmlReader(std::string_view text)
        : s_(text) {}

    // The tree; element 0 is the root.
    std::vector<Element> read() {
        std::vector<std::size_t> open; // the elements whose end tag is still to come, innermost last
        bool                     rootSeen = false;
        while (i_ < s_.size()) {
            if (!at("<")) {
                const std::size_t end  = std::min(s_.find('<', i_), s_.size());
                const std::size_t from = line_;
                std::string       text = expand(s_.substr(i_, end - i_));
                advance(end - i_);
                if (open.empty()) {
                    if (!trimBlanks(text).empty()) {
                        throwAtLine(kXml, from, "text outside the root element");
                    }
                } else {
                    tree_[open.back()].text += text;
                }
            } else if (at("<?")) {
                skipPast("?>", "a processing instruction is not closed");
            } else if (at("<!--")) {
                skipPast("-->", "a comment is not closed");
            } else if (at("<![CDATA[")) {
                const std::size_t from = line_;
                advance(9);
                const std::size_t end = s_.find("]]>", i_);
                if (end == std::string_view::npos) {
                    throwAtLine(kXml, from, "a CDATA section is not closed");
                }
                if (open.empty()) {
                    throwAtLine(kXml, from, "a CDATA section outside the root element");
                }
                tree_[open.back()].text += s_.substr(i_, end - i_);
                advance(end + 3 - i_);
            } else if (at("<!DOCTYPE")) {
                fail("a document type declaration (<!DOCTYPE), which this reader does not process");
            } else if (at("<!")) {
                fail("an unknown markup declaration ('<!')");
            } else if (at("</")) {
                advance(2);
                const std::string name = this->name();
                skipBlanks();
                if (!at(">")) {
                    fail("expected '>' to end the end tag </" + name);
                }
                advance(1);
                if (open.empty() || tree_[open.back()].name != name) {
                    fail("the end tag </" + name + "> does not match "
                         + (open.empty() ? std::string("any open element") : "<" + tree_[open.back()].name + ">"));
                }
                open.pop_back();
            } else {
                const std::size_t from = line_;
                advance(1);
                Element element;
                element.name     = name();
                element.line     = from;
                const bool empty = attributes();
                if (open.empty()) {
                    if (rootSeen) {
                        throwAtLine(kXml, from, "a second root element <" + element.name + ">");
                    }
                    rootSeen = true;
                } else {
                    tree_[open.back()].children.push_back(tree_.size());
                }
                tree_.push_back(std::move(element));
                if (!empty) {
                    if (open.size() == kMaxDepth) {
                        throwAtLine(kXml, from, "elements nested deeper than " + std::to_string(kMaxDepth) + " levels");
                    }
                    open.push_back(tree_.size() - 1);
                }
            }
        }
        if (!open.empty()) {
            throwAtLine(kXml, tree_[open.back()].line, "the element <" + tree_[open.back()].name + "> is not closed");
        }
        if (!rootSeen) {
            fail("no root element");
        }
        return std::move(tree_);
    }

private:
    std::string_view     s_;
    std::size_t          i_{0};
    std::size_t          line_{1};
    std::vector<Element> tree_;

    [[nodiscard]] bool at(std::string_view p) const { return s_.substr(i_, p.size()) == p; }

    [[noreturn]] void fail(const std::string& what) const { throwAtLine(kXml, line_, what); }

    void advance(std::size_t n) {
        for (std::size_t k = 0; k < n; ++k) {
            if (s_[i_++] == '\n') {
                ++line_;
            }
        }
    }

    void skipBlanks() {
        while (i_ < s_.size() && isBlank(s_[i_])) {
            advance(1);
        }
    }

    void skipPast(std::string_view end, const char* unclosed) {
        const std::size_t at = s_.find(end, i_);
        if (at == std::string_view::npos) {
            fail(unclosed);
        }
        advance(at + end.size() - i_);
    }

    std::string name() {
        const std::size_t start = i_;
        if (i_ == s_.size() || !isNameStart(s_[i_])) {
            fail("expected an element or attribute name");
        }
        while (i_ < s_.size() && isNameChar(s_[i_])) {
            ++i_;
        }
        return std::string(s_.substr(start, i_ - start));
    }

    // The attributes of a start tag, checked and thrown away, and its '>' or "/>". Returns whether the tag was
    // "/>", an element with no content.
    bool attributes() {
        while (true) {
            const bool blank = i_ < s_.size() && isBlank(s_[i_]);
            skipBlanks();
            if (at("/>")) {
                advance(2);
                return true;
            }
            if (at(">")) {
                advance(1);
                return false;
            }
            if (!blank) {
                fail(i_ == s_.size() ? "a start tag is not closed" : "expected a blank, '>' or '/>' in a start tag");
            }
            (void)name();
            skipBlanks();
            if (!at("=")) {
                fail("expected '=' after an attribute name");
            }
            advance(1);
            skipBlanks();
            if (!at("\"") && !at("'")) {
                fail("an attribute value is not in quotes");
            }
            const char        quote = s_[i_];
            const std::size_t end   = s_.find(quote, i_ + 1);
            if (end == std::string_view::npos) {
                fail("an attribute value is not closed");
            }
            const std::string_view value = s_.substr(i_ + 1, end - i_ - 1);
            if (value.find('<') != std::string_view::npos) {
                fail("'<' inside an attribute value");
            }
            (void)expand(value);
            advance(end + 1 - i_);
        }
    }

    // Character data with its entity and character references replaced. `raw` starts at the cursor (for the line
    // numbers of the errors).
    std::string expand(std::string_view raw) const {
        std::string out;
        out.reserve(raw.size());
        std::size_t line = line_;
        for (std::size_t k = 0; k < raw.size(); ++k) {
            const char c = raw[k];
            if (c == '\n') {
                ++line;
            }
            if (c != '&') {
                out += c;
                continue;
            }
            const std::size_t semicolon = raw.find(';', k);
            if (semicolon == std::string_view::npos) {
                throwAtLine(kXml, line, "an '&' that does not start an entity reference");
            }
            const std::string_view ref = raw.substr(k + 1, semicolon - k - 1);
            k                          = semicolon;
            if (ref == "lt") {
                out += '<';
            } else if (ref == "gt") {
                out += '>';
            } else if (ref == "amp") {
                out += '&';
            } else if (ref == "quot") {
                out += '"';
            } else if (ref == "apos") {
                out += '\'';
            } else if (ref.size() >= 2 && ref[0] == '#') {
                const bool             hex    = ref[1] == 'x';
                const std::string_view digits = ref.substr(hex ? 2 : 1);
                std::uint32_t          cp     = 0;
                bool                   ok     = !digits.empty() && digits.size() <= 8;
                for (const char d : digits) {
                    if (!ok) {
                        break;
                    }
                    int v = -1;
                    if (d >= '0' && d <= '9') {
                        v = d - '0';
                    } else if (hex && d >= 'a' && d <= 'f') {
                        v = d - 'a' + 10;
                    } else if (hex && d >= 'A' && d <= 'F') {
                        v = d - 'A' + 10;
                    }
                    ok = v >= 0;
                    cp = cp * (hex ? 16 : 10) + static_cast<std::uint32_t>(v < 0 ? 0 : v);
                }
                if (!ok || cp == 0 || cp > 0x10FFFF || (cp >= 0xD800 && cp <= 0xDFFF)) {
                    throwAtLine(kXml, line, "a bad character reference '&" + std::string(ref) + ";'");
                }
                appendUtf8(out, cp);
            } else {
                throwAtLine(kXml, line, "an unknown entity '&" + std::string(ref) + ";'");
            }
        }
        return out;
    }
};

// The children of `parent` named `name` (without namespace prefix).
std::vector<std::size_t> childrenNamed(const std::vector<Element>& tree, std::size_t parent, std::string_view name) {
    std::vector<std::size_t> out;
    for (const std::size_t c : tree[parent].children) {
        if (localName(tree[c].name) == name) {
            out.push_back(c);
        }
    }
    return out;
}

// The leaf elements of `block` (those with no element inside them) as keywords of `record`.
void addKeywords(const std::vector<Element>& tree, std::size_t block, OmmRecord& record) {
    for (const std::size_t c : tree[block].children) {
        if (tree[c].children.empty()) {
            record.fields.emplace_back(std::string(localName(tree[c].name)), std::string(trimBlanks(tree[c].text)));
        }
    }
}

// One <omm> as a record: the keywords of body/segment/metadata, body/segment/data/meanElements and
// body/segment/data/tleParameters.
OmmRecord readOmm(const std::vector<Element>& tree, std::size_t omm) {
    OmmRecord                      record{{}, tree[omm].line};
    const std::vector<std::size_t> bodies = childrenNamed(tree, omm, "body");
    const std::vector<std::size_t> segments =
        bodies.size() == 1 ? childrenNamed(tree, bodies[0], "segment") : std::vector<std::size_t>{};
    if (bodies.size() != 1 || segments.size() != 1) {
        throwAtLine(kXml, tree[omm].line, "an <omm> without exactly one body/segment");
    }
    for (const std::size_t metadata : childrenNamed(tree, segments[0], "metadata")) {
        addKeywords(tree, metadata, record);
    }
    for (const std::size_t data : childrenNamed(tree, segments[0], "data")) {
        for (const std::size_t block : childrenNamed(tree, data, "meanElements")) {
            addKeywords(tree, block, record);
        }
        for (const std::size_t block : childrenNamed(tree, data, "tleParameters")) {
            addKeywords(tree, block, record);
        }
    }
    return record;
}

} // namespace

std::vector<OmmRecord> readOmmXml(std::string_view text) {
    const std::vector<Element> tree = XmlReader(skipByteOrderMark(text)).read();
    const std::string_view     root = localName(tree[0].name);
    if (root == "omm") {
        return {readOmm(tree, 0)};
    }
    if (root != "ndm") {
        throwAtLine(kXml, tree[0].line, "the root element <" + tree[0].name + "> is neither <ndm> nor <omm>");
    }
    std::vector<OmmRecord> records;
    for (const std::size_t omm : childrenNamed(tree, 0, "omm")) {
        records.push_back(readOmm(tree, omm));
    }
    return records;
}

} // namespace astro::detail
