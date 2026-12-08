// test/unit/test_mpi_writer.cpp -- MpiWriter (src/mpi_writer.h): finished cohorts written into a
// shared output file at offsets that are assigned later.
//
// The contract checked here, with two writers on one file standing in for two ranks (one that
// writes its cohorts whole, one that writes only whole 1 MiB blocks and hands out the edges):
// whatever the order in which cohorts are submitted and placed, the file ends up as the cohorts
// in order after the header, for cohorts that are empty, shorter than a block, exactly on block
// borders and several blocks long; an edge message carries only bytes outside the cohort's whole
// blocks, and none where the cohort starts or ends on a border; with a tiny memory cap the text
// is parked in the spill directory (and nothing is left there), or without one the writer says
// it is full until the cohorts are placed; a malformed edge message goes to the error handler.

#include "doctest/doctest.h"

#include "mpi_writer.h"

#include <dirent.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct TmpDir {
    std::string path;
    TmpDir()
    {
        const char *dir = getenv("TMPDIR");
        path = std::string(dir && *dir ? dir : "/tmp") + "/bwa3_mpi_writer.XXXXXX";
        REQUIRE(mkdtemp(&path[0]) != NULL);
    }
    ~TmpDir()
    {
        for (const std::string &f : entries()) unlink((path + "/" + f).c_str());
        rmdir(path.c_str());
    }
    std::vector<std::string> entries() const
    {
        std::vector<std::string> out;
        DIR *d = opendir(path.c_str());
        if (d == NULL) return out;
        while (struct dirent *e = readdir(d))
            if (strcmp(e->d_name, ".") != 0 && strcmp(e->d_name, "..") != 0) out.push_back(e->d_name);
        closedir(d);
        return out;
    }
};

std::string slurp(const std::string &path)
{
    std::string out;
    const int fd = open(path.c_str(), O_RDONLY);
    REQUIRE(fd >= 0);
    std::vector<char> buf(1 << 20);
    for (;;) {
        const ssize_t r = read(fd, buf.data(), buf.size());
        REQUIRE(r >= 0);
        if (r == 0) break;
        out.append(buf.data(), (size_t) r);
    }
    close(fd);
    return out;
}

// The text of cohort k: n bytes that depend on k and on the position.
std::string cohort_text(int64_t k, int64_t n)
{
    std::string t((size_t) n, 0);
    uint32_t x = (uint32_t) k * 2654435761u + 12345u;
    for (int64_t i = 0; i < n; ++i) {
        x = x * 1664525u + 1013904223u;
        t[(size_t) i] = (char) ('A' + (x >> 24) % 26);
    }
    return t;
}

char *heap_copy(const std::string &t)
{
    char *p = (char *) malloc(t.size() ? t.size() : 1);
    REQUIRE(p != NULL);
    memcpy(p, t.data(), t.size());
    return p;
}

const int64_t kBlock = MPI_EDGE_ALIGN;

// Sizes that put cohort borders before, on and after block borders. The header is 1000 bytes.
const int64_t kSizes[] = { 5, 0, kBlock - 1005, kBlock, 3 * kBlock + 17, 1, kBlock - 18, 2 * kBlock,
                           0, 700000, 700000, kBlock / 2, 4 * kBlock - 1, 1 };
const int kN = (int) (sizeof(kSizes) / sizeof(kSizes[0]));
const int64_t kHeader = 1000;

// Runs all cohorts through two writers (even cohorts: whole; odd: blocks plus edges) with the
// given memory cap and spill directory, submitting in the order `order`. Returns the file.
std::string run_two_writers(const std::vector<int> &order, int64_t cap, const char *spill, bool place_late,
                            double *spilled)
{
    TmpDir dir;
    const std::string path = dir.path + "/out.sam";
    const std::string header((size_t) kHeader, '@');
    int fd = open(path.c_str(), O_RDWR | O_CREAT, 0600);
    REQUIRE(fd >= 0);
    REQUIRE(write(fd, header.data(), header.size()) == (ssize_t) header.size());
    close(fd);

    MpiWriter *w[2];
    for (int i = 0; i < 2; ++i) w[i] = mpi_writer_open(open(path.c_str(), O_RDWR), cap, spill);
    const int edge_fd = mpi_writer_fd(w[0]);

    std::vector<int64_t> off((size_t) kN);
    int64_t at = kHeader;
    for (int k = 0; k < kN; ++k) {
        off[(size_t) k] = at;
        at += kSizes[k];
    }
    auto place = [&](int k) {
        if (k % 2 == 0) {
            mpi_writer_place(w[0], k, off[(size_t) k], NULL);
            return;
        }
        std::vector<char> edge;
        mpi_writer_place(w[1], k, off[(size_t) k], &edge);
        REQUIRE((int64_t) edge.size() >= MPI_EDGE_HDR);
        int64_t hdr[4];
        memcpy(hdr, edge.data(), sizeof(hdr));
        const int64_t end = off[(size_t) k] + kSizes[k];
        CAPTURE(k);
        // only bytes outside the cohort's whole blocks, each piece shorter than a block
        CHECK(hdr[1] < kBlock);
        CHECK(hdr[3] < kBlock);
        CHECK(hdr[1] + hdr[3] <= kSizes[k]);
        if (hdr[1] > 0) CHECK(hdr[0] == off[(size_t) k]);
        if (hdr[3] > 0) CHECK(hdr[2] + hdr[3] == end);
        if (off[(size_t) k] % kBlock == 0 && kSizes[k] >= kBlock) CHECK(hdr[1] == 0);
        if (end % kBlock == 0 && kSizes[k] >= kBlock) CHECK(hdr[3] == 0);
        if (hdr[1] > 0 && hdr[1] < kSizes[k]) CHECK((hdr[0] + hdr[1]) % kBlock == 0);
        if (hdr[3] > 0 && hdr[3] < kSizes[k]) CHECK(hdr[2] % kBlock == 0);
        mpi_writer_edge(edge_fd, edge.data(), (int64_t) edge.size());
    };

    for (int k : order) {
        mpi_writer_submit(w[k % 2], k, heap_copy(cohort_text(k, kSizes[k])), kSizes[k]);
        if (!place_late) place(k);
    }
    if (place_late) {
        if (spill == NULL && cap < kBlock) CHECK(mpi_writer_full(w[0]));
        for (int k = 0; k < kN; ++k) place(k);
    }
    double sp[2] = { 0, 0 }, written[2] = { 0, 0 };
    for (int i = 1; i >= 0; --i) mpi_writer_finish(w[i], NULL, &written[i], &sp[i]);
    if (spilled) *spilled = sp[0] + sp[1];
    CHECK(written[0] + written[1] <= (double) (at - kHeader));
    return slurp(path);
}

std::string expected_file()
{
    std::string f((size_t) kHeader, '@');
    for (int k = 0; k < kN; ++k) f += cohort_text(k, kSizes[k]);
    return f;
}

struct EdgeError : std::runtime_error {
    explicit EdgeError(const char *m) : std::runtime_error(m) {}
};
void throw_edge_error(const char *msg) { throw EdgeError(msg); }

}   // namespace

TEST_CASE("mpi_writer: cohorts land in order whatever the order of submission")
{
    const std::string want = expected_file();
    std::vector<int> fwd, rev, mixed;
    for (int k = 0; k < kN; ++k) fwd.push_back(k);
    for (int k = kN - 1; k >= 0; --k) rev.push_back(k);
    for (int k = 0; k < kN; ++k) mixed.push_back((k * 5 + 3) % kN);

    for (const std::vector<int> *order : { &fwd, &rev, &mixed })
        for (bool late : { false, true }) {
            CAPTURE(late);
            const std::string got = run_two_writers(*order, 1LL << 30, NULL, late, NULL);
            CHECK(got.size() == want.size());
            CHECK((got == want));
        }
}

TEST_CASE("mpi_writer: a tiny memory cap parks the text in the spill directory")
{
    const std::string want = expected_file();
    std::vector<int> order;
    for (int k = 0; k < kN; ++k) order.push_back(k);
    TmpDir spill;
    double spilled = 0;
    const std::string got = run_two_writers(order, 1, spill.path.c_str(), true, &spilled);
    CHECK((got == want));
    CHECK(spilled > 0);
    CHECK(spill.entries().empty());   // the spill file has no name while it is in use
}

TEST_CASE("mpi_writer: without a spill directory the writer reports that it is full")
{
    const std::string want = expected_file();
    std::vector<int> order;
    for (int k = 0; k < kN; ++k) order.push_back(k);
    double spilled = -1;
    const std::string got = run_two_writers(order, 1, NULL, true, &spilled);   // checks full()
    CHECK((got == want));
    CHECK(spilled == 0);
}

TEST_CASE("mpi_writer: a malformed edge message goes to the error handler")
{
    TmpDir dir;
    const std::string path = dir.path + "/out.sam";
    const int fd = open(path.c_str(), O_RDWR | O_CREAT, 0600);
    REQUIRE(fd >= 0);
    mpi_writer_on_error(throw_edge_error);
    int64_t hdr[4] = { 0, 10, 100, 10 };   // promises 20 bytes, carries 3
    std::vector<char> msg(sizeof(hdr) + 3);
    memcpy(msg.data(), hdr, sizeof(hdr));
    CHECK_THROWS_AS(mpi_writer_edge(fd, msg.data(), (int64_t) msg.size()), EdgeError);
    CHECK_THROWS_AS(mpi_writer_edge(fd, msg.data(), 5), EdgeError);
    mpi_writer_on_error(NULL);
    close(fd);
}
