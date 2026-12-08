// test/unit/test_mpi_scan.cpp -- fq_scan_next (src/mpi_scan.h): the cohort borders of FASTQ
// input, found without parsing reads.
//
// The contract checked here: for the same input and the same size, the scan ends every cohort
// where the reader of `mem` (bseq_read_fast) ends its batch -- same number of reads, same number
// of bases -- for paired files, one file and an interleaved file, reads of varying length, CRLF
// line ends, comments, empty lines between reads and a last read without a line end; the text
// lengths it reports tile each file without gap or overlap, so a second reader handed
// [start, start + len) of both files reads exactly that cohort; with keep_text the cohort's text
// is those bytes; input that is not four-line FASTQ is an error with a message.

#include "doctest/doctest.h"

#include "bwa.h"
#include "fast_reader.h"
#include "fast_reader_bseq.h"
#include "mpi_scan.h"
#include "read_arena.h"
#include "read_source.h"

#include <fcntl.h>
#include <unistd.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

struct TmpFile {
    std::string path;
    explicit TmpFile(const std::string &bytes)
    {
        const char *dir = getenv("TMPDIR");
        path = std::string(dir && *dir ? dir : "/tmp") + "/bwa3_mpi_scan.XXXXXX";
        const int fd = mkstemp(&path[0]);
        REQUIRE(fd >= 0);
        REQUIRE(write(fd, bytes.data(), bytes.size()) == (ssize_t) bytes.size());
        close(fd);
    }
    ~TmpFile() { unlink(path.c_str()); }
};

struct Style {
    const char *eol;       // line end
    bool comment;          // "@name comment"
    bool blank_lines;      // an empty line after some reads
    bool no_final_eol;     // the last read has no line end
    int min_len, max_len;
};

// n reads; `mate` only changes the names.
std::string make_fastq(int n, unsigned seed, const Style &st, int mate)
{
    std::string t;
    uint32_t x = seed;
    for (int i = 0; i < n; ++i) {
        x = x * 1664525u + 1013904223u;
        const int len = st.min_len + (int) ((x >> 10) % (uint32_t) (st.max_len - st.min_len + 1));
        t += "@r" + std::to_string(i) + "/" + std::to_string(mate);
        if (st.comment) t += " BC:Z:ACGT";
        t += st.eol;
        for (int j = 0; j < len; ++j) t += "ACGT"[(x >> (2 * (j % 13))) & 3];
        t += st.eol;
        t += "+";
        t += st.eol;
        t.append((size_t) len, 'I');
        if (!(st.no_final_eol && i == n - 1)) t += st.eol;
        if (st.blank_lines && (x >> 29) == 0 && i != n - 1) t += st.eol;
    }
    return t;
}

struct Batch {
    int64_t n_reads, bases;
};

// The batches the reader of `mem` cuts.
std::vector<Batch> reader_batches(const std::string &f1, const std::string &f2, int64_t size)
{
    const char *err = NULL;
    fast_reader_t *r1 = fast_reader_dopen(open(f1.c_str(), O_RDONLY), &err);
    REQUIRE(r1 != NULL);
    fast_reader_t *r2 = f2.empty() ? NULL : fast_reader_dopen(open(f2.c_str(), O_RDONLY), &err);
    void *k1 = fast_kseq_init(r1), *k2 = r2 ? fast_kseq_init(r2) : NULL;
    std::vector<Batch> out;
    for (int guard = 0; guard < 100000; ++guard) {
        int n = 0;
        int64_t bases = 0;
        read_arena_t *arena = NULL;
        bseq1_t *seqs = bseq_read_fast(size, &n, k1, k2, &bases, &arena, 1);
        if (n == 0) break;
        for (int i = 0; i < n; ++i) free(seqs[i].comment);
        free(seqs);
        if (arena) read_arena_destroy(arena);
        const Batch b = { n, bases };
        out.push_back(b);
    }
    fast_kseq_destroy(k1);
    fast_reader_close(r1);
    if (r2) {
        fast_kseq_destroy(k2);
        fast_reader_close(r2);
    }
    return out;
}

struct Cohorts {
    std::vector<ScanCohort> c;
    std::string err;
};

Cohorts scan(const std::string &f1, const std::string &f2, int64_t size, bool keep_text)
{
    const RsPos p0 = { 0, 0 };
    TextIn *s1 = rs_open(f1.c_str(), RS_PLAIN, p0, 1);
    TextIn *s2 = f2.empty() ? NULL : rs_open(f2.c_str(), RS_PLAIN, p0, 1);
    REQUIRE(s1 != NULL);
    FqScan *s = fq_scan_open(s1, f1.c_str(), s2, f2.c_str(), keep_text);
    Cohorts out;
    for (int guard = 0; guard < 100000; ++guard) {
        ScanCohort c;
        const int r = fq_scan_next(s, size, &c);
        if (r < 0) out.err = fq_scan_error(s);
        if (r <= 0) break;
        out.c.push_back(c);
    }
    fq_scan_close(s);
    return out;
}

// The scan and the reader agree, and the scan's ranges tile the files.
void check_agreement(const std::string &t1, const std::string &t2, int64_t size)
{
    CAPTURE(size);
    TmpFile f1(t1), f2(t2);
    const std::string p2 = t2.empty() ? "" : f2.path;
    const std::vector<Batch> want = reader_batches(f1.path, p2, size);
    REQUIRE(want.size() > 0);

    for (bool keep : { false, true }) {
        CAPTURE(keep);
        Cohorts got = scan(f1.path, p2, size, keep);
        CHECK(got.err == "");
        REQUIRE(got.c.size() == want.size());
        int64_t at[2] = { 0, 0 };
        for (size_t i = 0; i < want.size(); ++i) {
            CAPTURE(i);
            const ScanCohort &c = got.c[i];
            CHECK(c.n_reads == want[i].n_reads);
            CHECK(c.bases == want[i].bases);
            if (keep) {
                REQUIRE(c.text != NULL);
                CHECK(std::string(c.text, (size_t) c.len[0]) == t1.substr((size_t) at[0], (size_t) c.len[0]));
                if (!t2.empty())
                    CHECK(std::string(c.text + c.len[0], (size_t) c.len[1])
                          == t2.substr((size_t) at[1], (size_t) c.len[1]));
                free(c.text);
            } else {
                CHECK(c.text == NULL);
                CHECK(c.pos[0].a == at[0]);
                if (!t2.empty()) CHECK(c.pos[1].a == at[1]);
            }
            at[0] += c.len[0];
            at[1] += c.len[1];
        }
        CHECK(at[0] == (int64_t) t1.size());
        CHECK(at[1] == (int64_t) t2.size());
    }

    // a reader handed one cohort's bytes of each file reads exactly that cohort
    Cohorts got = scan(f1.path, p2, size, false);
    int64_t at[2] = { 0, 0 };
    for (size_t i = 0; i < got.c.size(); ++i) {
        const ScanCohort &c = got.c[i];
        TmpFile g1(t1.substr((size_t) at[0], (size_t) c.len[0]));
        TmpFile g2(t2.empty() ? "" : t2.substr((size_t) at[1], (size_t) c.len[1]));
        const std::vector<Batch> one = reader_batches(g1.path, t2.empty() ? "" : g2.path, size);
        CAPTURE(i);
        REQUIRE(one.size() == 1);
        CHECK(one[0].n_reads == c.n_reads);
        CHECK(one[0].bases == c.bases);
        at[0] += c.len[0];
        at[1] += c.len[1];
    }
}

const Style kPlain = { "\n", false, false, false, 150, 150 };
const Style kVaried = { "\n", true, false, false, 30, 400 };
const Style kCrlf = { "\r\n", true, false, false, 50, 250 };
const Style kBlank = { "\n", false, true, false, 80, 120 };
const Style kNoEol = { "\n", false, false, true, 100, 151 };

}   // namespace

TEST_CASE("mpi_scan: paired files, cohort borders of the reader")
{
    for (const Style *st : { &kPlain, &kVaried, &kCrlf, &kBlank, &kNoEol }) {
        const std::string t1 = make_fastq(3000, 11, *st, 1), t2 = make_fastq(3000, 12, *st, 2);
        for (int64_t size : { (int64_t) 1, (int64_t) 1000, (int64_t) 30000, (int64_t) 123457,
                              (int64_t) 100000000 })
            check_agreement(t1, t2, size);
    }
}

TEST_CASE("mpi_scan: one file, cohorts end at an even read count")
{
    for (const Style *st : { &kPlain, &kVaried, &kCrlf, &kNoEol }) {
        const std::string t = make_fastq(4001, 13, *st, 1);   // an odd number of reads
        for (int64_t size : { (int64_t) 1, (int64_t) 777, (int64_t) 50000, (int64_t) 100000000 })
            check_agreement(t, "", size);
    }
}

TEST_CASE("mpi_scan: input that is not four-line FASTQ is an error")
{
    SUBCASE("FASTA")
    {
        TmpFile f(">r1\nACGT\n>r2\nACGT\n");
        const Cohorts got = scan(f.path, "", 1000, false);
        CHECK(got.c.empty());
        CHECK(got.err.find("FASTA") != std::string::npos);
    }
    SUBCASE("quality shorter than the sequence")
    {
        TmpFile f("@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nII\n");
        const Cohorts got = scan(f.path, "", 1000, false);
        CHECK(got.err.find("not FASTQ") != std::string::npos);
        CHECK(got.err.find(f.path) != std::string::npos);
    }
    SUBCASE("cut off after the sequence")
    {
        TmpFile f("@r1\nACGT\n+\nIIII\n@r2\nACGT\n");
        const Cohorts got = scan(f.path, "", 1000, false);
        CHECK(got.err.find("not FASTQ") != std::string::npos);
    }
}
