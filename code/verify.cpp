// verify.cpp -- finite checks for "Small and large square values in Sun's A283366".
//
// a(n) counts integer triples (x,y,z) with x^2 + y^2 + 2z^2 = 2n+1 and
// h = 2x + y + z a square (0 included) or a power of two (1 = 2^0 included).
// Formula (1): with m = 2n+1 and N = 11m,
//     a(n) = sum over allowed h with 2h^2 < N of (1 + [11 | h]) * R(N - 2h^2),
// where R(d) = #{(u,v) odd, positive : u^2 + 11v^2 = 4d}.
//
// Build:  g++ -O3 -std=c++17 verify.cpp -o verify      (add -fopenmp to use all cores)
// Run:    ./verify 100000000
//
// All arithmetic is 64-bit: 4N reaches 8.8e9 at n = 10^8, which overflows 32 bits.
// R is stored for odd d only, one byte per entry (capped at 255), at index (d-1)/2,
// which equals floor((u^2+11v^2)/8) because u^2 + 11v^2 = 4 mod 8 for odd u, v.
// At n = 10^8 the table has 1.1e9 entries (about 1.1 GB).
//
// Part 1: formula (1) against direct enumeration, uncapped, for 0 <= n <= min(nmax, 15881).
// Part 2: zeros and singletons of a(n) for 0 <= n <= nmax (counts capped at two).
// Part 3: the same for squares alone, and for every n with fewer than two square
//         representations the separate contributions of h = 2, 8, 32, 128, ...;
//         then the Section 8 claims about {2,8} and {2,8,32,128}.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <set>
#include <algorithm>

typedef std::uint64_t u64;
typedef std::int64_t i64;

static bool is_square(i64 h) {
    if (h < 0) return false;
    i64 r = (i64)std::llround(std::sqrt((double)h));
    while (r * r > h) --r;
    while ((r + 1) * (r + 1) <= h) ++r;
    return r * r == h;
}
static bool is_pow2(i64 h) { return h > 0 && (h & (h - 1)) == 0; }

struct Low { i64 n; int sq; int full; std::vector<int> pw; };  // pw[k]: R at h = 2^(2k+1)

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: %s nmax\n", argv[0]); return 1; }
    const i64 nmax = std::atoll(argv[1]);
    const u64 Nmax = 11ULL * (2ULL * (u64)nmax + 1);
    const u64 lim = 4ULL * Nmax;
    std::vector<std::uint8_t> R((Nmax - 1) / 2 + 1, 0);
    for (u64 v = 1; 11 * v * v < lim; v += 2) {
        const u64 b = 11 * v * v;
        for (u64 u = 1; u * u + b <= lim; u += 2) {
            const u64 i = (u * u + b) / 8;          // = ((u^2+11v^2)/4 - 1)/2
            if (R[i] < 255) ++R[i];
        }
    }
    auto Rof = [&](u64 d) -> int { return R[(d - 1) / 2]; };

    // Part 1: direct enumeration versus formula (1), uncapped.
    const i64 nsmall = std::min<i64>(nmax, 15881);
    {
        const i64 M = 2 * nsmall + 1;
        std::vector<i64> direct(nsmall + 1, 0);
        const i64 B = (i64)std::sqrt((double)M) + 1;
        for (i64 x = -B; x <= B; ++x)
            for (i64 y = -B; y <= B; ++y) {
                const i64 s = x * x + y * y;
                if (s > M) continue;
                for (i64 z = -B; z <= B; ++z) {
                    const i64 m = s + 2 * z * z;
                    if (m > M || (m & 1) == 0) continue;
                    const i64 h = 2 * x + y + z;
                    if (is_square(h) || is_pow2(h)) direct[(m - 1) / 2]++;
                }
            }
        i64 bad = 0;
        for (i64 n = 0; n <= nsmall; ++n) {
            const u64 N = 11ULL * (2 * n + 1);
            i64 a = 0;
            for (i64 h = 0; 2 * (u64)h * h < N; ++h)
                if (is_square(h) || is_pow2(h)) a += (h % 11 == 0 ? 2 : 1) * Rof(N - 2 * (u64)h * h);
            if (a != direct[n]) ++bad;
        }
        std::printf("Part 1: formula (1) vs direct enumeration, 0 <= n <= %lld: %lld mismatches\n",
                    (long long)nsmall, (long long)bad);
    }

    // Parts 2 and 3: capped counts.
    std::vector<Low> low;
    #pragma omp parallel
    {
        std::vector<Low> mine;
        #pragma omp for schedule(dynamic, 100000)
        for (i64 n = 0; n <= nmax; ++n) {
            const u64 N = 11ULL * (2 * (u64)n + 1);
            int sq = 0;
            for (u64 w = 0;; ++w) {
                const u64 h = w * w;
                if (2 * h * h >= N) break;
                sq += (w % 11 == 0 ? 2 : 1) * Rof(N - 2 * h * h);
                if (sq >= 2) break;
            }
            if (sq < 2) {
                Low L; L.n = n; L.sq = sq; L.full = sq;
                for (u64 h = 2; 2 * h * h < N; h *= 4) { int r = Rof(N - 2 * h * h); L.pw.push_back(r); L.full += r; }
                mine.push_back(L);
            }
        }
        #pragma omp critical
        low.insert(low.end(), mine.begin(), mine.end());
    }
    std::sort(low.begin(), low.end(), [](const Low& a, const Low& b) { return a.n < b.n; });

    auto print_list = [](const char* label, const std::vector<i64>& v) {
        std::printf("%s (%zu):", label, v.size());
        for (i64 x : v) std::printf(" %lld", (long long)x);
        std::printf("\n");
    };
    std::vector<i64> z, s, zs, ss;
    for (const Low& L : low) {
        if (L.full == 0) z.push_back(L.n);
        if (L.full == 1) s.push_back(L.n);
        if (L.sq == 0) zs.push_back(L.n);
        if (L.sq == 1) ss.push_back(L.n);
    }
    std::printf("Part 2: 0 <= n <= %lld\n", (long long)nmax);
    print_list("  zeros of a(n)", z);
    print_list("  singletons of a(n)", s);
    std::printf("Part 3: squares alone\n");
    print_list("  zeros", zs);
    print_list("  singletons", ss);

    // Count with squares plus a set S of odd-exponent powers of two (S given by exponents).
    auto count_with = [](const Low& L, const std::set<int>& S) {
        int c = L.sq;
        for (size_t k = 0; k < L.pw.size(); ++k) if (S.count(2 * (int)k + 1)) c += L.pw[k];
        return c;
    };
    std::set<int> all;
    for (int e = 1; e < 64; e += 2) all.insert(e);
    const std::set<int> S1 = {1, 3}, S2 = {1, 3, 5, 7};
    bool pos = true, tri = true;
    for (const Low& L : low) {
        if (count_with(L, S1) == 0) pos = false;
        if (std::min(count_with(L, S2), 2) != std::min(L.full, 2)) tri = false;
    }
    std::printf("  squares + {2,8} positive at every n: %s\n", pos ? "yes" : "NO");
    std::printf("  squares + {2,8,32,128} keeps zero / one / at least two at every n: %s\n", tri ? "yes" : "NO");
    // Necessity: delete one of 2, 8, 32, 128 while keeping every other power of two.
    // Print the first index where a zero appears and the first index where the
    // capped count (zero / one / at least two) changes at all.
    for (int e : {1, 3, 5, 7}) {
        std::set<int> T = all; T.erase(e);
        long long firstzero = -1, firstchange = -1; int zb = 0, cb = 0, ca = 0;
        for (const Low& L : low) {
            const int before = std::min(L.full, 2), after = std::min(count_with(L, T), 2);
            if (firstchange < 0 && before != after) { firstchange = L.n; cb = before; ca = after; }
            if (firstzero < 0 && after == 0 && before > 0) { firstzero = L.n; zb = before; }
        }
        std::printf("  delete h = %llu, keep all other powers: ", 1ULL << e);
        if (firstzero >= 0) std::printf("first new zero at n = %lld (%d -> 0); ", firstzero, zb);
        else std::printf("no new zero; ");
        std::printf("first change at n = %lld (%d -> %d)\n", firstchange, cb, ca);
    }
    return 0;
}
