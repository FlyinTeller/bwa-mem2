// test/unit/test_read_source.cpp -- TextIn (src/read_source.h): read files as text that can be
// entered in the middle.
//
// The contract checked here: rs_kind() tells plain, BGZF and other files apart; a source opened
// at the start delivers the whole text, whatever the size of the requests; for any text offset
// t that forget() has not passed, a second source opened at pos_of(t) delivers exactly the text
// from t on (plain and BGZF, one and several inflating threads, also for offsets in blocks that
// have not been read yet and across empty blocks); a damaged or cut off BGZF file is an error and
// not a short text; rs_wrap_reader() delivers the text of an open fast_reader.

#include "doctest/doctest.h"

#include "fast_reader.h"
#include "read_source.h"

#include <fcntl.h>
#include <libdeflate.h>
#include <unistd.h>
#include <zlib.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

// A file in the system's temp directory that is removed with the object.
struct TmpFile {
    std::string path;
    explicit TmpFile(const std::string &bytes)
    {
        const char *dir = getenv("TMPDIR");
        path = std::string(dir && *dir ? dir : "/tmp") + "/bwa3_read_source.XXXXXX";
        const int fd = mkstemp(&path[0]);
        REQUIRE(fd >= 0);
        REQUIRE(write(fd, bytes.data(), bytes.size()) == (ssize_t) bytes.size());
        close(fd);
    }
    ~TmpFile() { unlink(path.c_str()); }
};

// FASTQ-like text of about n bytes: lines of varying length.
std::string make_text(size_t n, unsigned seed)
{
    std::string t;
    uint32_t x = seed;
    while (t.size() < n) {
        x = x * 1664525u + 1013904223u;
        const size_t len = 20 + (x >> 16) % 180;
        t += '@';
        for (size_t i = 0; i < len; ++i) t += "ACGT"[(x >> (2 * (i % 12))) & 3];
        t += '\n';
    }
    return t;
}

// One BGZF block holding `text` (may be empty: the end-of-file block).
std::string bgzf_block(const std::string &text)
{
    struct libdeflate_compressor *c = libdeflate_alloc_compressor(6);
    REQUIRE(c != NULL);
    std::vector<char> body(libdeflate_deflate_compress_bound(c, text.size()) + 16);
    const size_t n = libdeflate_deflate_compress(c, text.data(), text.size(), body.data(), body.size());
    libdeflate_free_compressor(c);
    REQUIRE(n > 0);
    const size_t total = 18 + n + 8;
    REQUIRE(total <= 65536);
    const uint32_t crc = libdeflate_crc32(0, text.data(), text.size());
    const uint32_t isize = (uint32_t) text.size();
    std::string b;
    const unsigned char head[18] = { 0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 'B', 'C', 2, 0,
                                     (unsigned char) ((total - 1) & 0xff),
                                     (unsigned char) ((total - 1) >> 8) };
    b.append((const char *) head, sizeof(head));
    b.append(body.data(), n);
    for (int i = 0; i < 4; ++i) b += (char) ((crc >> (8 * i)) & 0xff);
    for (int i = 0; i < 4; ++i) b += (char) ((isize >> (8 * i)) & 0xff);
    return b;
}

// `text` as a BGZF file with blocks of varying size, some of them empty.
std::string bgzf_file(const std::string &text, unsigned seed)
{
    std::string f;
    uint32_t x = seed;
    for (size_t p = 0; p < text.size();) {
        x = x * 1664525u + 1013904223u;
        size_t len = 1 + (x >> 12) % 30000;
        if (len > text.size() - p) len = text.size() - p;
        f += bgzf_block(text.substr(p, len));
        p += len;
        if ((x >> 28) == 0) f += bgzf_block("");   // an empty block in the middle
    }
    f += bgzf_block("");
    return f;
}

// Everything a source still delivers, asked for in pieces of `piece` bytes. ok: no error.
std::string drain(TextIn *in, size_t piece, bool *ok)
{
    std::string out;
    std::vector<char> buf(piece);
    *ok = true;
    for (;;) {
        const int64_t r = in->read(buf.data(), (int64_t) piece);
        if (r < 0) {
            *ok = false;
            break;
        }
        out.append(buf.data(), (size_t) r);
        if ((size_t) r < piece) break;
    }
    return out;
}

// The text from offset t on, read by a second source opened where `in` says.
std::string from(TextIn *in, const std::string &path, int kind, int64_t t, int threads)
{
    const RsPos p = in->pos_of(t);
    REQUIRE(p.a >= 0);
    TextIn *second = rs_open(path.c_str(), kind, p, threads);
    REQUIRE(second != NULL);
    bool ok = false;
    const std::string rest = drain(second, 70001, &ok);
    CHECK(ok);
    delete second;
    return rest;
}

}   // namespace

TEST_CASE("read_source: kinds of files")
{
    const std::string text = make_text(5000, 1);
    TmpFile plain(text), bgzf(bgzf_file(text, 2)), empty("");
    CHECK(rs_kind(plain.path.c_str()) == RS_PLAIN);
    CHECK(rs_kind(bgzf.path.c_str()) == RS_BGZF);
    CHECK(rs_kind("/nonexistent/reads.fq") == RS_STREAM);

    // ordinary gzip is a stream: it cannot be entered in the middle
    TmpFile gz("");
    gzFile g = gzopen(gz.path.c_str(), "wb");
    REQUIRE(g != NULL);
    REQUIRE(gzwrite(g, text.data(), (unsigned) text.size()) == (int) text.size());
    gzclose(g);
    CHECK(rs_kind(gz.path.c_str()) == RS_STREAM);

    const RsPos p0 = { 0, 0 };
    CHECK(rs_open(gz.path.c_str(), RS_STREAM, p0, 1) == NULL);
    CHECK(rs_open("/nonexistent/reads.fq", RS_PLAIN, p0, 1) == NULL);
}

TEST_CASE("read_source: a plain file can be entered at any offset")
{
    const std::string text = make_text(300000, 3);
    TmpFile f(text);
    const RsPos p0 = { 0, 0 };
    for (size_t piece : { (size_t) 1, (size_t) 4096, (size_t) 1000000 }) {
        if (piece == 1 && text.size() > 20000) continue;   // byte-wise only makes sense on small text
        TextIn *in = rs_open(f.path.c_str(), RS_PLAIN, p0, 1);
        REQUIRE(in != NULL);
        bool ok = false;
        CHECK(drain(in, piece, &ok) == text);
        CHECK(ok);
        for (int64_t t : { (int64_t) 0, (int64_t) 1, (int64_t) 123457, (int64_t) text.size() })
            CHECK(from(in, f.path, RS_PLAIN, t, 1) == text.substr((size_t) t));
        delete in;
    }
}

TEST_CASE("read_source: a BGZF file can be entered at any text offset")
{
    const std::string text = make_text(2500000, 4);
    TmpFile f(bgzf_file(text, 5));
    const RsPos p0 = { 0, 0 };
    for (int threads : { 1, 3 }) {
        CAPTURE(threads);
        TextIn *in = rs_open(f.path.c_str(), RS_BGZF, p0, threads);
        REQUIRE(in != NULL);

        // offsets in blocks that have not been read yet
        CHECK(from(in, f.path, RS_BGZF, 0, threads) == text);

        // read on in uneven pieces; after each, earlier offsets up to the last forget() resolve
        std::string got;
        std::vector<char> buf(200000);
        uint32_t x = 99;
        int64_t forgotten = 0;
        for (;;) {
            x = x * 1664525u + 1013904223u;
            const int64_t want = 1 + (int64_t) ((x >> 8) % buf.size());
            const int64_t r = in->read(buf.data(), want);
            REQUIRE(r >= 0);
            got.append(buf.data(), (size_t) r);
            const int64_t t = forgotten + (int64_t) ((x >> 4) % (uint32_t) (got.size() - forgotten + 1));
            CAPTURE(t);
            const std::string rest = from(in, f.path, RS_BGZF, t, threads);
            CHECK(rest.size() == text.size() - (size_t) t);
            CHECK(rest == text.substr((size_t) t));
            if ((x >> 30) == 0) {
                forgotten = t;
                in->forget(t);
            }
            if (r < want) break;
        }
        CHECK(got == text);
        CHECK(from(in, f.path, RS_BGZF, (int64_t) text.size(), threads).empty());
        delete in;
    }
}

TEST_CASE("read_source: damaged BGZF is an error, not a short text")
{
    const std::string text = make_text(400000, 6);
    const std::string good = bgzf_file(text, 7);
    const RsPos p0 = { 0, 0 };
    bool ok = true;

    SUBCASE("cut off inside a block")
    {
        TmpFile f(good.substr(0, good.size() / 2));
        TextIn *in = rs_open(f.path.c_str(), RS_BGZF, p0, 2);
        REQUIRE(in != NULL);
        drain(in, 65536, &ok);
        CHECK_FALSE(ok);
        CHECK(std::string(in->error()).size() > 0);
        delete in;
    }
    SUBCASE("a flipped byte in the compressed data")
    {
        std::string bad = good;
        bad[bad.size() / 3] ^= 0x55;
        TmpFile f(bad);
        TextIn *in = rs_open(f.path.c_str(), RS_BGZF, p0, 2);
        REQUIRE(in != NULL);
        drain(in, 65536, &ok);
        CHECK_FALSE(ok);
        delete in;
    }
}

TEST_CASE("read_source: the text of an open reader")
{
    const std::string text = make_text(700000, 8);
    TmpFile f(bgzf_file(text, 9));
    const char *err = NULL;
    fast_reader_t *fr = fast_reader_dopen(open(f.path.c_str(), O_RDONLY), &err);
    REQUIRE(fr != NULL);
    TextIn *in = rs_wrap_reader(fr);
    bool ok = false;
    CHECK(drain(in, 123456, &ok) == text);
    CHECK(ok);
    delete in;
    fast_reader_close(fr);
}

TEST_CASE("read_source: a hint of how much will be read does not change the text")
{
    const std::string text = make_text(3000000, 10);
    TmpFile f(bgzf_file(text, 11));
    const RsPos p0 = { 0, 0 };
    TextIn *first = rs_open(f.path.c_str(), RS_BGZF, p0, 1);
    REQUIRE(first != NULL);
    for (int threads : { 1, 4 })
        for (int64_t t : { (int64_t) 0, (int64_t) 70000, (int64_t) 1234567 })
            for (int64_t n : { (int64_t) 0, (int64_t) 1, (int64_t) 65536, (int64_t) 500000 }) {
                CAPTURE(threads);
                CAPTURE(t);
                CAPTURE(n);
                TextIn *in = rs_open(f.path.c_str(), RS_BGZF, first->pos_of(t), threads);
                REQUIRE(in != NULL);
                in->expect(n);
                std::vector<char> buf((size_t) n + 1);
                CHECK(in->read(buf.data(), n) == n);
                CHECK(std::string(buf.data(), (size_t) n) == text.substr((size_t) t, (size_t) n));
                // reading past the hint still delivers the rest
                bool ok = false;
                CHECK(drain(in, 99991, &ok) == text.substr((size_t) (t + n)));
                CHECK(ok);
                delete in;
            }
    delete first;
}

TEST_CASE("read_source: reading ahead delivers the same text and positions")
{
    const std::string text = make_text(2000000, 12);
    TmpFile f(bgzf_file(text, 13));
    const RsPos p0 = { 0, 0 };
    for (int depth : { 1, 3 }) {
        CAPTURE(depth);
        TextIn *in = rs_read_ahead(rs_open(f.path.c_str(), RS_BGZF, p0, 2), 100000, depth);
        std::string got;
        std::vector<char> buf(77777);
        for (;;) {
            const int64_t r = in->read(buf.data(), (int64_t) buf.size());
            REQUIRE(r >= 0);
            got.append(buf.data(), (size_t) r);
            // what has been delivered can be entered, although the source is further on
            const int64_t t = (int64_t) got.size() - r / 2;
            CHECK(from(in, f.path, RS_BGZF, t, 1) == text.substr((size_t) t));
            if (r < (int64_t) buf.size()) break;
        }
        CHECK(got == text);
        delete in;
    }

    // an error of the source arrives after the text before it
    const std::string whole = bgzf_file(text, 13);
    TmpFile cut(whole.substr(0, whole.size() / 2));
    TextIn *in = rs_read_ahead(rs_open(cut.path.c_str(), RS_BGZF, p0, 1), 65536, 2);
    bool ok = true;
    drain(in, 4096, &ok);
    CHECK_FALSE(ok);
    CHECK(std::string(in->error()).size() > 0);
    delete in;
}
