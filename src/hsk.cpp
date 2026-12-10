// hsk.cpp - haplotype-specific k-mer toolkit (no alignment)
// subcommands:
//   scan     : scan FASTQ (stdin) for marker k-mers, write per-molecule hit evidence
//   hapkmers : exhaustive haplotype-specific single-copy k-mers of a set of haplotypes
//   link     : bridge and one-sided read counts of every split between consecutive markers
//   linkmix  : the contigs the one-sided reads also carry, and bounds of the junction from their hits
// build: g++ -O3 -std=c++17 -pthread -o hsk hsk.cpp -lz
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cctype>
#include <string>
#include <vector>
#include <algorithm>
#include <iostream>
#include <thread>
#include <zlib.h>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <deque>
#include <memory>
#include <cstring>
#include <unistd.h>
#include <functional>
#include <cmath>
#include <map>
using namespace std;
using u64 = uint64_t; using u32 = uint32_t; using u16 = uint16_t; using u8 = uint8_t;
using i32 = int32_t; using i64 = int64_t;
static const u64 EMPTY = ~0ULL;

static inline u64 splitmix64(u64 x){
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
static inline u64 mask_for(int k){ return (k >= 32) ? ~0ULL : ((1ULL << (2 * k)) - 1); }

// side token: "A".."Z"/"a".."z" -> 0..25, otherwise decimal index
static int side_index(const char* tok){
    if (!tok || !*tok) return -1;
    const char* p = tok;
    if (*p >= '0' && *p <= '9') return atoi(p);
    if (*p >= 'A' && *p <= 'Z') return *p - 'A';
    if (*p >= 'a' && *p <= 'z') return *p - 'a';
    return -1;
}
// split a line into whitespace/tab separated fields (in place)
static int split_fields(char* line, char* out[], int maxf){
    int n = 0; char* p = line;
    while (*p && n < maxf) {
        while (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r') ++p;
        if (!*p) break;
        out[n++] = p;
        while (*p && *p != ' ' && *p != '\t' && *p != '\n' && *p != '\r') ++p;
        if (*p) { *p = 0; ++p; }
    }
    return n;
}
static inline int b2(char c){
    switch(c){
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

struct Roller {
    int k; u64 mask, shift; u64 fwd = 0, rev = 0; int run = 0;
    Roller(int kk): k(kk), mask(mask_for(kk)), shift(2 * (kk - 1)) {}
    inline void reset(){ fwd = 0; rev = 0; run = 0; }
    inline bool push(char c){
        int b = b2(c);
        if (b < 0) { reset(); return false; }
        fwd = ((fwd << 2) | (u64)b) & mask;
        rev = (rev >> 2) | ((u64)(3 - b) << shift);
        ++run;
        return run >= k;
    }
    inline u64 canon() const { return fwd < rev ? fwd : rev; }
};

struct KmerHash {
    vector<u64> keys; vector<u32> vals; u64 mask = 0;
    void init(size_t n){
        u64 cap = 16; while (cap < n * 2) cap <<= 1;
        keys.assign(cap, EMPTY); vals.assign(cap, 0); mask = cap - 1;
    }
    inline u64 slot(u64 k) const {
        u64 i = splitmix64(k) & mask;
        while (keys[i] != EMPTY && keys[i] != k) i = (i + 1) & mask;
        return i;
    }
};

struct Fasta {
    vector<string> names, seqs;
    size_t total() const { size_t t = 0; for (auto& s : seqs) t += s.size(); return t; }
};

static bool load_fasta(const string& path, Fasta& fa){
    gzFile f = gzopen(path.c_str(), "rb");
    if (!f) { fprintf(stderr, "[hsk] cannot open %s\n", path.c_str()); return false; }
    vector<char> buf; string name, seq;
    char tmp[1 << 16];
    bool first = true;
    while (gzgets(f, tmp, sizeof(tmp))) {
        if (tmp[0] == '>') {
            if (!first) { fa.names.push_back(name); fa.seqs.push_back(seq); }
            first = false;
            name.clear(); seq.clear();
            for (char* p = tmp + 1; *p && *p != '\n' && *p != '\r'; ++p) name.push_back(*p);
        } else {
            for (char* p = tmp; *p && *p != '\n' && *p != '\r'; ++p) {
                char c = *p;
                if (c >= 'a' && c <= 'z') c = (char)(c - 'a' + 'A');
                seq.push_back(c);
            }
        }
    }
    if (!first) { fa.names.push_back(name); fa.seqs.push_back(seq); }
    gzclose(f);
    return true;
}

static inline bool low_complex(const char* s, int k){
    int hom = 1;
    char prev = s[0];
    for (int i = 1; i < k; ++i) {
        if (s[i] == prev) { if (++hom >= 10) return true; }
        else { hom = 1; prev = s[i]; }
    }
    // dinucleotide repeat
    if (k >= 4) {
        int runs = 1;
        int p1 = (b2(s[0]) << 2) | b2(s[1]);
        for (int i = 2; i < k; ++i) {
            int q = (b2(s[i-1]) << 2) | b2(s[i]);
            if (q == p1) { if (++runs >= 10) return true; }
            else { runs = 1; p1 = q; }
        }
    }
    int gc = 0, at = 0;
    for (int i = 0; i < k; ++i) { char c = s[i]; if (c == 'G' || c == 'C') ++gc; else ++at; }
    if (gc < 3 || at < 3) return true;
    return false;
}

static inline u64 encode_fwd(const char* s, int k){
    u64 v = 0;
    for (int i = 0; i < k; ++i) v = (v << 2) | (u64)b2(s[i]);
    return v;
}
static inline u64 revcomp(u64 v, int k){
    u64 r = 0;
    for (int i = 0; i < k; ++i) { r = (r << 2) | (u64)(3 - (v & 3)); v >>= 2; }
    return r;
}

static void usage(){
    fprintf(stderr,
        "hsk - haplotype-specific k-mer toolkit\n"
        "  hsk scan  --markers markers.tsv --k 31 --out evidence.bin --names names.tsv.gz --stats scan_stats.tsv\n"
        "  hsk hapkmers --fa-list haps.txt --k 31 --out cand.k31.tsv.gz --stats stats.txt [--max-mem-gb 40]\n"
        "  hsk link    --markers M --evidence E --k 31 --out-cand C --out-kept K --stats S"
        " [--window auto|N] [--window-span auto|BP] [--threads N]\n"
        "  hsk linkmix --kept K --cand C --evidence E --k 31 --window W --out O [--threads N]\n"
        "             (FASTQ from stdin; markers.tsv columns: marker_id side contig_id pos asm_fwd canon)\n");
}

struct Marker {
    u32 id; u64 asm_fwd; u64 canon; u32 pos; u32 contig; u8 side;
};

// ================= threaded scan =================
static const u64 BLOOM_BITS2 = 1ULL << 25;
struct ScanCounts2 {
    u64 reads = 0, bases = 0, hitReads = 0, hits = 0;
    vector<u64> sideHits;
    void addHitSide(u32 s) {
        if (s >= sideHits.size()) sideHits.resize((size_t)s + 1, 0);
        ++sideHits[s];
    }
};
struct ScanBatch2 {
    string text;
    u32 first = 0;
    u32 nreads = 0;
};
struct ScanWorker2 {
    FILE* ev = nullptr;
    FILE* nm = nullptr;
    string evPath, nmPath;
    std::mutex mtx;
    std::condition_variable cv;
    std::deque<ScanBatch2> q;
    bool stop = false;
    ScanCounts2 c;
    std::thread th;
};

static void process_scan_batch2(const string& data, u32 firstRidx, int k,
                                const vector<Marker>& M, KmerHash& H, const vector<u64>& bloom,
                                string& evOut, string& namesOut, ScanCounts2& c){
    const char* p = data.data();
    const char* end = p + data.size();
    u32 ridx = firstRidx;
    vector<pair<u32,u8>> hits; hits.reserve(64);
    vector<u32> offs; offs.reserve(64);
    while (p < end) {
        const char* l1 = p; while (p < end && *p != '\n') ++p; if (p >= end) break; const char* e1 = p; ++p;
        const char* l2 = p; while (p < end && *p != '\n') ++p; if (p >= end) break; const char* e2 = p; ++p;
        const char* l3 = p; while (p < end && *p != '\n') ++p; if (p >= end) break; ++p;
        const char* l4 = p; while (p < end && *p != '\n') ++p; if (p >= end) break; ++p;
        (void)l3; (void)l4;
        u32 L = (u32)(e2 - l2);
        if (L == 0) { ++ridx; continue; }
        ++c.reads; c.bases += L;
        if (e1 > l1) {
            const char* q = l1;
            if (*q == '@') ++q;
            char tmp[16];
            int tl = snprintf(tmp, sizeof(tmp), "%u", ridx);
            namesOut.append(tmp, (size_t)tl); namesOut.push_back('\t');
            namesOut.append(q, (size_t)(e1 - q)); namesOut.push_back('\n');
        }
        hits.clear(); offs.clear();
        Roller R(k);
        for (u32 i = 0; i < L; ++i) {
            if (!R.push(l2[i])) continue;
            u64 canon = R.canon();
            u64 bidx = splitmix64(canon) & (BLOOM_BITS2 - 1);
            if (!(bloom[bidx >> 6] & (1ULL << (bidx & 63)))) continue;
            u64 s = H.slot(canon);
            if (H.keys[s] != canon) continue;
            u32 midx = H.vals[s];
            if (midx >= M.size()) continue;
            u8 dir = (R.fwd == M[midx].asm_fwd) ? 0 : 1;
            hits.push_back({midx, dir});
            offs.push_back(i - (u32)k + 1);
        }
        if (!hits.empty()) {
            ++c.hitReads; c.hits += hits.size();
            for (auto& hh : hits) c.addHitSide(M[hh.first].side);
            size_t nh = hits.size();
            size_t old = evOut.size();
            evOut.resize(old + 12 + nh * 9);
            memcpy(&evOut[old], &ridx, 4);
            memcpy(&evOut[old + 4], &L, 4);
            u32 nh32 = (u32)nh;
            memcpy(&evOut[old + 8], &nh32, 4);
            size_t pos2 = old + 12;
            for (size_t j = 0; j < nh; ++j) {
                u32 outid = M[hits[j].first].id;
                memcpy(&evOut[pos2], &outid, 4);
                memcpy(&evOut[pos2 + 4], &offs[j], 4);
                evOut[pos2 + 8] = hits[j].second;
                pos2 += 9;
            }
        }
        ++ridx;
    }
}

static void scan_worker_fn(ScanWorker2* w, int k, const vector<Marker>* Mp, KmerHash* Hp, const vector<u64>* bloom, u32 firstRidx){
    (void)firstRidx;
    string evOut, namesOut;
    while (true) {
        ScanBatch2 b;
        {
            std::unique_lock<std::mutex> lk(w->mtx);
            w->cv.wait(lk, [&]{ return w->stop || !w->q.empty(); });
            if (w->q.empty()) { if (w->stop) break; else continue; }
            b = std::move(w->q.front()); w->q.pop_front();
        }
        evOut.clear(); namesOut.clear();
        ScanCounts2 cc;
        process_scan_batch2(b.text, b.first, k, *Mp, *Hp, *bloom, evOut, namesOut, cc);
        if (!evOut.empty()) fwrite(evOut.data(), 1, evOut.size(), w->ev);
        if (!namesOut.empty()) fwrite(namesOut.data(), 1, namesOut.size(), w->nm);
        w->c.reads += cc.reads; w->c.bases += cc.bases;
        w->c.hitReads += cc.hitReads; w->c.hits += cc.hits;
        if (w->c.sideHits.size() < cc.sideHits.size()) w->c.sideHits.resize(cc.sideHits.size(), 0);
        for (size_t i = 0; i < cc.sideHits.size(); ++i) w->c.sideHits[i] += cc.sideHits[i];
    }
}
static int scan_threaded(int k, vector<Marker>& M, KmerHash& H, const vector<u64>& bloom,
                         const string& outPath, const string& namesPath, const string& statsPath,
                         int nThreads){
    vector<std::unique_ptr<ScanWorker2>> W;
    for (int i = 0; i < nThreads; ++i) {
        auto w = std::make_unique<ScanWorker2>();
        char tmpl[] = "/tmp/hsk_scan_ev_XXXXXX";
        int fd = mkstemp(tmpl); if (fd < 0) { fprintf(stderr, "[hsk] mkstemp failed\n"); return 1; }
        w->evPath = tmpl; w->ev = fdopen(fd, "w+b");
        char tmpl2[] = "/tmp/hsk_scan_nm_XXXXXX";
        int fd2 = mkstemp(tmpl2); if (fd2 < 0) return 1;
        w->nmPath = tmpl2; w->nm = fdopen(fd2, "w+b");
        w->th = std::thread(scan_worker_fn, w.get(), k, &M, &H, &bloom, 0);
        W.push_back(std::move(w));
    }
    auto dispatch = [&](string& batch, u32 first, u32 nreads) {
        ScanBatch2 b; b.text = std::move(batch); b.first = first; b.nreads = nreads;
        size_t best = 0, bestq = (size_t)-1;
        for (size_t i = 0; i < W.size(); ++i) {
            std::lock_guard<std::mutex> lk(W[i]->mtx);
            if (W[i]->q.size() < bestq) { bestq = W[i]->q.size(); best = i; }
        }
        {
            std::lock_guard<std::mutex> lk(W[best]->mtx);
            W[best]->q.push_back(std::move(b));
        }
        W[best]->cv.notify_one();
        batch.clear();
    };
    string carry, batch;
    batch.reserve(8 << 20);
    vector<char> rbuf(8 << 20);
    u32 nextRidx = 0, batchFirst = 0, batchN = 0;
    while (true) {
        size_t got = fread(rbuf.data(), 1, rbuf.size(), stdin);
        if (got == 0) break;
        carry.append(rbuf.data(), got);
        size_t pos = 0;
        while (true) {
            // find a complete 4-line record starting at pos
            size_t p = pos; int need = 4;
            while (need > 0) {
                const char* q = (const char*)memchr(carry.data() + p, '\n', carry.size() - p);
                if (!q) break;
                p = (size_t)(q - carry.data()) + 1;
                --need;
            }
            if (need > 0) break;
            size_t rlen = p - pos;
            batch.append(carry.data() + pos, rlen);
            ++batchN; ++nextRidx;
            pos = p;
            if (batch.size() >= (4u << 20) || batchN >= 4096) {
                if (batchN > 0) dispatch(batch, batchFirst, batchN);
                batchFirst = nextRidx; batchN = 0;
            }
        }
        carry.erase(0, pos);
    }
    if (batchN > 0) dispatch(batch, batchFirst, batchN);
    for (auto& w : W) { { std::lock_guard<std::mutex> lk(w->mtx); w->stop = true; } w->cv.notify_one(); }
    for (auto& w : W) w->th.join();
    // merge evidence (order arbitrary; consumers do not require read order)
    FILE* out = fopen(outPath.c_str(), "wb");
    if (!out) return 1;
    u32 magic = 0x48534B31, kk = (u32)k, nm = (u32)M.size();
    fwrite(&magic, 4, 1, out); fwrite(&kk, 4, 1, out); fwrite(&nm, 4, 1, out);
    u64 nReads = 0, nBases = 0, nHitReads = 0, nHits = 0;
    vector<u64> sideHits;
    vector<char> cbuf(1 << 20);
    for (auto& w : W) {
        fflush(w->ev); fseek(w->ev, 0, SEEK_SET);
        size_t r;
        while ((r = fread(cbuf.data(), 1, cbuf.size(), w->ev)) > 0) fwrite(cbuf.data(), 1, r, out);
        nReads += w->c.reads; nBases += w->c.bases; nHitReads += w->c.hitReads; nHits += w->c.hits;
        if (sideHits.size() < w->c.sideHits.size()) sideHits.resize(w->c.sideHits.size(), 0);
        for (size_t i = 0; i < w->c.sideHits.size(); ++i) sideHits[i] += w->c.sideHits[i];
    }
    fclose(out);
    gzFile ng = namesPath.empty() ? nullptr : gzopen(namesPath.c_str(), "wb");
    if (ng) {
        gzprintf(ng, "read_idx\tread_name\n");
        for (auto& w : W) {
            fflush(w->nm); fseek(w->nm, 0, SEEK_SET);
            size_t r;
            while ((r = fread(cbuf.data(), 1, cbuf.size(), w->nm)) > 0) gzwrite(ng, cbuf.data(), (unsigned)r);
        }
        gzclose(ng);
    }
    if (!statsPath.empty()) {
        FILE* f = fopen(statsPath.c_str(), "w");
        fprintf(f, "metric\tvalue\nreads\t%llu\nbases\t%llu\nreads_with_hits\t%llu\ntotal_hits\t%llu\nmarkers\t%zu\nk\t%d\nthreads\t%d\n",
                (unsigned long long)nReads, (unsigned long long)nBases, (unsigned long long)nHitReads,
                (unsigned long long)nHits, M.size(), k, nThreads);
        for (size_t i = 0; i < sideHits.size(); ++i) fprintf(f, "hits_side%zu\t%llu\n", i, (unsigned long long)sideHits[i]);
        fclose(f);
    }
    for (auto& w : W) {
        if (w->ev) fclose(w->ev);
        if (w->nm) fclose(w->nm);
        unlink(w->evPath.c_str()); unlink(w->nmPath.c_str());
    }
    fprintf(stderr, "[hsk] threaded scan done threads=%d reads=%llu bases=%llu hit_reads=%llu hits=%llu\n",
            nThreads, (unsigned long long)nReads, (unsigned long long)nBases,
            (unsigned long long)nHitReads, (unsigned long long)nHits);
    return 0;
}

static int cmd_scan(int argc, char** argv){
    string markerPath, outPath, namesPath, statsPath;
    int k = 31; int nThreads = 1;
    for (int i = 2; i < argc; ++i) {
        string a = argv[i];
        auto nxt = [&]() -> string { if (i + 1 >= argc) exit(2); return string(argv[++i]); };
        if (a == "--markers") markerPath = nxt();
        else if (a == "--k") k = stoi(nxt());
        else if (a == "--out") outPath = nxt();
        else if (a == "--names") namesPath = nxt();
        else if (a == "--stats") statsPath = nxt();
        else if (a == "--threads") nThreads = stoi(nxt());
        else { usage(); return 2; }
    }
    if (markerPath.empty() || outPath.empty()) { usage(); return 2; }
    vector<Marker> M;
    KmerHash H;
    {
        gzFile mg = gzopen(markerPath.c_str(), "rb");
        if (!mg) { fprintf(stderr, "[hsk] cannot open %s\n", markerPath.c_str()); return 1; }
        char line[1024];
        while (gzgets(mg, line, sizeof(line))) {
            // columns: marker_id side contig_id pos asm_fwd canon
            char* fld[8]; int nf = split_fields(line, fld, 8);
            if (fld[0][0] < '0' || fld[0][0] > '9') continue;
            if (nf < 6) continue;
            if (fld[0][0] < '0' || fld[0][0] > '9') continue;
            if (fld[0][0] < '0' || fld[0][0] > '9') continue;
            if (fld[0][0] < '0' || fld[0][0] > '9') continue;
            if (fld[0][0] < '0' || fld[0][0] > '9') continue;
            if (fld[0][0] < '0' || fld[0][0] > '9') continue;
            if (fld[0][0] < '0' || fld[0][0] > '9') continue;
            u32 id = (u32)strtoul(fld[0], nullptr, 10);
            int sidx = side_index(fld[1]);
            if (sidx < 0) continue;
            u32 contig = (u32)strtoul(fld[2], nullptr, 10);
            u32 pos = (u32)strtoul(fld[3], nullptr, 10);
            u64 af = strtoull(fld[4], nullptr, 10);
            u64 cn = strtoull(fld[5], nullptr, 10);
            Marker mk; mk.id = id; mk.asm_fwd = af; mk.canon = cn;
            mk.pos = pos; mk.contig = contig; mk.side = (u8)sidx;
            M.push_back(mk);
        }
        gzclose(mg);
    }
    H.init(M.size() + 16);
    for (size_t j = 0; j < M.size(); ++j) {
        u64 s = H.slot(M[j].canon);
        if (H.keys[s] == EMPTY) { H.keys[s] = M[j].canon; H.vals[s] = (u32)j; }
    }
    fprintf(stderr, "[hsk] markers: %zu\n", M.size());
    // bloom filter 2^25 bits (4 MB)
    static const u64 BLOOM_BITS = 1ULL << 25;
    vector<u64> bloom(BLOOM_BITS / 64, 0);
    for (auto& m : M) {
        u64 idx = splitmix64(m.canon) & (BLOOM_BITS - 1);
        bloom[idx >> 6] |= (1ULL << (idx & 63));
    }
    if (nThreads > 1) return scan_threaded(k, M, H, bloom, outPath, namesPath, statsPath, nThreads);
    FILE* out = fopen(outPath.c_str(), "wb");
    if (!out) { fprintf(stderr, "[hsk] cannot open %s\n", outPath.c_str()); return 1; }
    u32 magic = 0x48534B31;
    fwrite(&magic, 4, 1, out);
    u32 kk = (u32)k, nm = (u32)M.size();
    fwrite(&kk, 4, 1, out); fwrite(&nm, 4, 1, out);
    gzFile ng = namesPath.empty() ? nullptr : gzopen(namesPath.c_str(), "wb");
    if (ng) gzprintf(ng, "read_idx\tread_name\n");
    vector<u8> buf; buf.reserve(4 << 20);
    u64 nReads = 0, nBases = 0, nHitReads = 0, nHits = 0, hitsA = 0, hitsB = 0;
    string l1, l2, l3, l4;
    vector<pair<u32,u8>> hits; // marker id, dir
    vector<u32> offs;
    while (std::getline(cin, l1)) {
        if (l1.empty()) continue;
        if (!std::getline(cin, l2)) break;
        std::getline(cin, l3);
        std::getline(cin, l4);
        if (l2.empty()) continue;
        u32 idx = (u32)nReads;
        u32 L = (u32)l2.size();
        ++nReads; nBases += L;
        hits.clear(); offs.clear();
        Roller R(k);
        for (u32 i = 0; i < L; ++i) {
            if (!R.push(l2[i])) continue;
            u64 canon = R.canon();
            u64 bidx = splitmix64(canon) & (BLOOM_BITS - 1);
            if (!(bloom[bidx >> 6] & (1ULL << (bidx & 63)))) continue;
            u64 s = H.slot(canon);
            if (H.keys[s] != canon) continue;
            u32 midx = H.vals[s];
            if (midx >= M.size()) continue;
            u8 dir = (R.fwd == M[midx].asm_fwd) ? 0 : 1;
            hits.push_back({midx, dir});
            offs.push_back(i - (u32)k + 1);
        }
        if (ng) gzprintf(ng, "%u\t%s\n", idx, l1.c_str() + 1);
        if (hits.empty()) continue;
        ++nHitReads; nHits += hits.size();
        for (size_t j = 0; j < hits.size(); ++j) { if (M[hits[j].first].side == 0) ++hitsA; else ++hitsB; }
        u32 nh = (u32)hits.size();
        size_t need = 12 + (size_t)nh * 9;
        buf.clear();
        const u8* p1 = (const u8*)&idx; buf.insert(buf.end(), p1, p1 + 4);
        const u8* p2 = (const u8*)&L;   buf.insert(buf.end(), p2, p2 + 4);
        const u8* p3 = (const u8*)&nh;  buf.insert(buf.end(), p3, p3 + 4);
        for (u32 j = 0; j < nh; ++j) {
            u32 outid = M[hits[j].first].id;
            const u8* q1 = (const u8*)&outid; buf.insert(buf.end(), q1, q1 + 4);
            const u8* q2 = (const u8*)&offs[j];       buf.insert(buf.end(), q2, q2 + 4);
            buf.push_back(hits[j].second);
        }
        fwrite(buf.data(), 1, buf.size(), out);
    }
    fclose(out);
    if (ng) gzclose(ng);
    if (!statsPath.empty()) {
        FILE* f = fopen(statsPath.c_str(), "w");
        fprintf(f, "metric\tvalue\nreads\t%llu\nbases\t%llu\nreads_with_hits\t%llu\ntotal_hits\t%llu\nhits_sideA\t%llu\nhits_sideB\t%llu\nmarkers\t%zu\nk\t%d\n",
                (unsigned long long)nReads, (unsigned long long)nBases, (unsigned long long)nHitReads,
                (unsigned long long)nHits, (unsigned long long)hitsA, (unsigned long long)hitsB, M.size(), k);
        fclose(f);
    }
    fprintf(stderr, "[hsk] scan done reads=%llu bases=%llu hit_reads=%llu hits=%llu\n",
            (unsigned long long)nReads, (unsigned long long)nBases, (unsigned long long)nHitReads, (unsigned long long)nHits);
    return 0;
}



// ---------- read the per-molecule hit evidence in batches ----------
static void run_evidence_producer(FILE* ev, const std::function<void(string&, u32)>& dispatch, u64& nRecs){
    string carry, batch;
    vector<char> rbuf(8 << 20);
    size_t pos = 0;
    u64 n = 0;
    u32 bn = 0;
    while (true) {
        size_t got = fread(rbuf.data(), 1, rbuf.size(), ev);
        if (got == 0) break;
        carry.append(rbuf.data(), got);
        size_t i = 0;
        while (true) {
            if (carry.size() - i < 12) break;
            u32 nh = 0;
            memcpy(&nh, carry.data() + i + 8, 4);
            size_t need = 12 + (size_t)nh * 9;
            if (carry.size() - i < need) break;
            batch.append(carry.data() + i, need);
            i += need; ++bn; ++n;
            if (batch.size() >= (8u << 20)) { dispatch(batch, bn); batch.clear(); bn = 0; }
        }
        carry.erase(0, i);
    }
    if (bn) dispatch(batch, bn);
    nRecs = n;
}

struct HapSetTable {
    vector<u64> keys; vector<u8> counts; u64 mask = 0;
    void init(size_t expected){
        u64 cap = 1024;
        while (cap < (u64)expected * 2) cap <<= 1;
        keys.assign(cap, EMPTY); counts.assign(cap, 0); mask = cap - 1;
    }
    inline u64 slot(u64 k) const {
        u64 i = splitmix64(k) & mask;
        while (keys[i] != EMPTY && keys[i] != k) i = (i + 1) & mask;
        return i;
    }
    inline void add(u64 k){
        u64 i = slot(k);
        if (keys[i] == EMPTY) { keys[i] = k; counts[i] = 1; }
        else if (counts[i] < 255) ++counts[i];
    }
    inline void mark_shared(u64 k){
        u64 i = slot(k);
        if (keys[i] == k) counts[i] = 0;
    }
};

static int cmd_hapkmers(int argc, char** argv){
    string listPath, outPath, statsPath;
    int k = 31; double maxMemGB = 40.0; int onlyHap = -1;
    for (int i = 2; i < argc; ++i) {
        string a = argv[i];
        auto nxt = [&]() -> string { if (i + 1 >= argc) exit(2); return string(argv[++i]); };
        if (a == "--fa-list") listPath = nxt();
        else if (a == "--k") k = stoi(nxt());
        else if (a == "--out") outPath = nxt();
        else if (a == "--stats") statsPath = nxt();
        else if (a == "--max-mem-gb") maxMemGB = stod(nxt());
        else if (a == "--only-hap") onlyHap = stoi(nxt());
        else { usage(); return 2; }
    }
    if (listPath.empty() || outPath.empty()) { usage(); return 2; }
    if (k < 15 || k > 31) { fprintf(stderr, "[hsk] k must be 15..31\n"); return 2; }
    vector<string> paths;
    { FILE* f = fopen(listPath.c_str(), "r"); if (!f) { fprintf(stderr, "[hsk] cannot open %s\n", listPath.c_str()); return 1; }
      char buf[4096]; while (fgets(buf, sizeof(buf), f)) { string s(buf); while (!s.empty() && (s.back()=='\n'||s.back()=='\r'||s.back()==' '||s.back()=='\t')) s.pop_back(); if (!s.empty()) paths.push_back(s); } fclose(f); }
    const u32 K = (u32)paths.size();
    if (K < 2) { fprintf(stderr, "[hsk] need >=2 haplotypes\n"); return 1; }
    vector<Fasta> H(K);
    for (u32 i = 0; i < K; ++i) { if (!load_fasta(paths[i], H[i])) return 1; }
    u64 genomeBp = 0; for (auto& h : H) genomeBp += h.total();
    fprintf(stderr, "[hsk] hapkmers: %u haplotypes, %.3f Gb total\n", K, (double)genomeBp / 1e9);
    gzFile og = gzopen(outPath.c_str(), "wb");
    gzprintf(og, "canon\tcountA\tcountB\tside\tcontig_id\tpos\tasm_fwd\n");
    vector<u64> survivors;
    vector<u64> countsPerHap(K, 0);
    for (u32 hi = 0; hi < K; ++hi) {
        if (onlyHap >= 0 && (int)hi != onlyHap) continue;
        u64 hapBp = H[hi].total();
        u64 cap = 1024; while (cap < hapBp * 2) cap <<= 1;
        double memGB = (double)cap * 9.0 / 1e9;
        fprintf(stderr, "[hsk] hap %u: %.1f Mb, table cap=%llu (~%.1f GB)\n", hi, (double)hapBp/1e6, (unsigned long long)cap, memGB);
        if (memGB > maxMemGB) { fprintf(stderr, "[hsk] ERROR: table too large; raise --max-mem-gb or split haplotypes\n"); return 1; }
        HapSetTable T; T.init((size_t)hapBp);
        {
            const Fasta& F = H[hi];
            for (size_t ci = 0; ci < F.seqs.size(); ++ci) {
                const string& s = F.seqs[ci]; int L = (int)s.size(); Roller R(k);
                for (int i2 = 0; i2 < L; ++i2) {
                    if (!R.push(s[i2])) continue;
                    int pos = i2 - k + 1;
                    if (low_complex(s.c_str() + pos, k)) continue;
                    T.add(R.canon());
                }
            }
        }
        for (u32 hj = 0; hj < K; ++hj) {
            if (hj == hi) continue;
            const Fasta& F = H[hj];
            for (size_t ci = 0; ci < F.seqs.size(); ++ci) {
                const string& s = F.seqs[ci]; int L = (int)s.size(); Roller R(k);
                for (int i2 = 0; i2 < L; ++i2) {
                    if (!R.push(s[i2])) continue;
                    int pos = i2 - k + 1;
                    if (low_complex(s.c_str() + pos, k)) continue;
                    T.mark_shared(R.canon());
                }
            }
        }
        survivors.clear();
        for (u64 s2 = 0; s2 <= T.mask; ++s2) if (T.keys[s2] != EMPTY && T.counts[s2] == 1) survivors.push_back(T.keys[s2]);
        fprintf(stderr, "[hsk] hap %u: %zu hap-specific single-copy kmers\n", hi, survivors.size());
        countsPerHap[hi] = survivors.size();
        // positions: rebuild small hash of survivors
        KmerHash S; S.init((size_t)survivors.size() + 16);
        for (size_t z = 0; z < survivors.size(); ++z) { u64 sl = S.slot(survivors[z]); S.keys[sl] = survivors[z]; S.vals[sl] = (u32)z; }
        vector<u8> emitted(survivors.size(), 0);
        u64 found = 0;
        {
            const Fasta& F = H[hi];
            for (size_t ci = 0; ci < F.seqs.size(); ++ci) {
                const string& s = F.seqs[ci]; int L = (int)s.size(); Roller R(k);
                for (int i2 = 0; i2 < L; ++i2) {
                    if (!R.push(s[i2])) continue;
                    int pos = i2 - k + 1;
                    if (low_complex(s.c_str() + pos, k)) continue;
                    u64 canon = R.canon();
                    u64 sl = S.slot(canon);
                    if (S.keys[sl] != canon) continue;
                    u32 sid = S.vals[sl];
                    if (sid < emitted.size() && !emitted[sid]) {
                        emitted[sid] = 1; ++found;
                        u64 fwd = encode_fwd(s.c_str() + pos, k);
                        gzprintf(og, "%llu\t1\t0\t%u\t%u\t%d\t%llu\n", (unsigned long long)canon, hi, (unsigned)ci, pos, (unsigned long long)fwd);
                    }
                }
            }
        }
        fprintf(stderr, "[hsk] hap %u: located %llu/%zu marker positions\n", hi, (unsigned long long)found, survivors.size());
    }
    gzclose(og);
    if (!statsPath.empty()) {
        FILE* f = fopen(statsPath.c_str(), "w");
        fprintf(f, "metric\tvalue\nk\t%d\nnhaps\t%u\n", k, K);
        for (u32 i = 0; i < K; ++i) fprintf(f, "hap%u_specific_kmers\t%llu\n", i, (unsigned long long)countsPerHap[i]);
        fclose(f);
    }
    return 0;
}

// ================= k-mer linkage (switch-error detection) =================
//
// A haplotype-specific k-mer (marker) on a contig is supported by the reads
// that contain it. On a faithful contig the reads covering a window link the
// markers on both sides of every split in that window: a read supporting a
// marker left of the split also supports markers right of it. A switch error
// joins two haplotypes, so the markers left of the junction are supported by
// one set of reads and the markers right of it by another: no read links the
// two sides.
//
// For every split between consecutive kept markers, over the reads long enough
// to cover the whole window (W markers or span bp on each side of the split):
//   T   reads supporting at least one marker in the window
//   B   reads supporting markers on both sides of the split (bridges)
//   LO  reads supporting left markers only
//   RO  reads supporting right markers only
// Without a switch B ~ Binomial(T, q), where q follows from the per-site hit
// rate and the number of markers in the window; with a switch B is (close to)
// zero while LO and RO are non-zero.
static const u32 NONE32 = 0xFFFFFFFFu;

struct LinkMarker { u32 mid; int side; u32 cid; u32 pos; string cname; };

struct LinkCtx {
    int k = 21, W = 1, span = 0;     // window: W markers or span bp on each side
    double tolAbs = 20.0, tolFrac = 0.075, capAbs = 0.0, capFrac = 0.0;
    int iso = 5000;                  // a hit without another hit of the read within iso bp is a chance match
    vector<u32> gpos, gcontig;       // kept markers, sorted by contig then position
    vector<u32> giOf;                // marker id -> kept index, NONE32 when dropped
    vector<u32> cstart, cend;        // first / last kept marker of each contig
    vector<u32> up, down;            // farthest marker within span right / left of a marker
    vector<u32> lw, rw;              // first marker of the left window / last of the right window of a split
    vector<string> cname;
    u32 nG() const { return (u32)gpos.size(); }
    u32 nContigs() const { return (u32)cname.size(); }
};

struct LinkHit { u32 gi; i32 st; u32 f; };   // marker, implied alignment start, offset in contig orientation
struct LinkScratch { vector<LinkHit> hs, kept; vector<i32> sts; vector<u8> status; };

// P(X <= b) for X ~ Binomial(n, q)
static double binom_lower_tail(int n, int b, double q) {
    if (n <= 0) return 1.0;
    if (b < 0) return 0.0;
    if (b >= n) return 1.0;
    if (q <= 0.0) return 1.0;
    if (q >= 1.0) return 0.0;
    double lq = log(q), l1 = log1p(-q), s = 0.0, ln = lgamma((double)n + 1.0);
    for (int i = 0; i <= b; ++i)
        s += exp(ln - lgamma((double)i + 1.0) - lgamma((double)(n - i) + 1.0)
                 + i * lq + (n - i) * l1);
    return s > 1.0 ? 1.0 : s;
}

// Generic evidence driver: one producer feeds batches to N workers, each
// handled by fn(worker, batch, nrec).
template <class W, class F>
static void evidence_map(FILE* ev, vector<std::unique_ptr<W>>& ws, F fn) {
    for (auto& w : ws) {
        W* pw = w.get();
        w->th = std::thread([pw, &fn]() {
            while (true) {
                std::pair<string, u32> b;
                {
                    std::unique_lock<std::mutex> lk(pw->mtx);
                    pw->cv.wait(lk, [&]{ return pw->stop || !pw->q.empty(); });
                    if (pw->q.empty()) { if (pw->stop) break; else continue; }
                    b = std::move(pw->q.front()); pw->q.pop_front();
                }
                fn(*pw, b.first, b.second);
            }
        });
    }
    auto dispatch = [&](string& batch, u32 nrec) {
        size_t best = 0, bestq = (size_t)-1;
        for (size_t i = 0; i < ws.size(); ++i) {
            std::lock_guard<std::mutex> lk(ws[i]->mtx);
            if (ws[i]->q.size() < bestq) { bestq = ws[i]->q.size(); best = i; }
        }
        {
            std::lock_guard<std::mutex> lk(ws[best]->mtx);
            ws[best]->q.push_back(std::make_pair(std::move(batch), nrec));
        }
        ws[best]->cv.notify_one();
    };
    u64 nRecs = 0;
    run_evidence_producer(ev, dispatch, nRecs);
    for (auto& w : ws) { { std::lock_guard<std::mutex> lk(w->mtx); w->stop = true; } w->cv.notify_one(); }
    for (auto& w : ws) w->th.join();
}

// Open an evidence file, check its header and position past it.
static FILE* open_evidence(const string& path, int k) {
    FILE* ev = fopen(path.c_str(), "rb");
    if (!ev) { fprintf(stderr, "[hsk] cannot open %s\n", path.c_str()); return nullptr; }
    u32 hdr[3] = {0, 0, 0};
    if (fread(hdr, 4, 3, ev) != 3 || hdr[0] != 0x48534B31) {
        fprintf(stderr, "[hsk] bad evidence file %s\n", path.c_str());
        fclose(ev); return nullptr;
    }
    if ((int)hdr[1] != k)
        fprintf(stderr, "[hsk] WARNING: evidence was scanned with k=%u but k=%d is used\n", hdr[1], k);
    return ev;
}

static bool link_load_markers(const string& path, vector<LinkMarker>& M) {
    gzFile mg = gzopen(path.c_str(), "rb");
    if (!mg) { fprintf(stderr, "[hsk] cannot open %s\n", path.c_str()); return false; }
    char line[4096];
    while (gzgets(mg, line, sizeof(line))) {
        char* fld[12]; int nf = split_fields(line, fld, 12);
        if (nf < 7 || fld[0][0] < '0' || fld[0][0] > '9') continue;
        LinkMarker m;
        m.mid = (u32)strtoul(fld[0], nullptr, 10);
        m.side = side_index(fld[1]);
        if (m.side < 0) continue;
        m.cid = (u32)strtoul(fld[2], nullptr, 10);
        m.pos = (u32)strtoul(fld[3], nullptr, 10);
        m.cname = fld[6];
        M.push_back(m);
    }
    gzclose(mg);
    return true;
}

// Window of every split. Splits run over all consecutive kept markers of a
// contig, so the windows at the contig ends hold fewer markers.
static void link_build_windows(LinkCtx& C) {
    const u32 nG = C.nG();
    C.up.assign(nG, 0); C.down.assign(nG, 0); C.lw.assign(nG, 0); C.rw.assign(nG, 0);
    for (u32 c = 0; c < C.nContigs(); ++c) {
        if (C.cend[c] == NONE32) continue;
        const vector<u32>& gpos = C.gpos;
        for (u32 g = C.cstart[c]; g <= C.cend[c]; ++g) {
            u32 up = C.cend[c], down = C.cstart[c];
            if (C.span > 0) {
                up = (u32)(upper_bound(gpos.begin() + C.cstart[c], gpos.begin() + C.cend[c] + 1,
                                       gpos[g] + (u32)C.span) - gpos.begin()) - 1;
                down = (u32)(lower_bound(gpos.begin() + C.cstart[c], gpos.begin() + C.cend[c] + 1,
                                         gpos[g] > (u32)C.span ? gpos[g] - (u32)C.span : 0) - gpos.begin());
            }
            C.up[g] = up; C.down[g] = down;
        }
        for (u64 s = C.cstart[c]; s < C.cend[c]; ++s) {
            i64 a = (i64)s + 1 - C.W;
            if (a < (i64)C.cstart[c]) a = C.cstart[c];
            if ((i64)C.down[s] > a) a = C.down[s];
            C.lw[s] = (u32)a;
            i64 b = (i64)s + C.W;
            if (b > (i64)C.cend[c]) b = C.cend[c];
            if ((i64)C.up[s + 1] < b) b = C.up[s + 1];
            C.rw[s] = (u32)b;
        }
    }
}

// ---------- pass 1: read support per marker ----------
struct SupWorkerT {
    std::mutex mtx; std::condition_variable cv; std::deque<std::pair<string, u32>> q; bool stop = false;
    std::thread th; vector<u32> nReads; u64 nRecs = 0, sumRlen = 0;
};

static void sup_process(SupWorkerT& w, const string& data, u32 nid) {
    vector<u32> ids;
    size_t p = 0;
    while (p + 12 <= data.size()) {
        u32 rlen = 0, nh = 0;
        memcpy(&rlen, data.data() + p + 4, 4);
        memcpy(&nh, data.data() + p + 8, 4);
        p += 12;
        const u8* hb = (const u8*)data.data() + p;
        p += (size_t)nh * 9;
        ++w.nRecs; w.sumRlen += rlen;
        if (nh == 0) continue;
        ids.clear();
        for (u32 j = 0; j < nh; ++j) {
            u32 mid; memcpy(&mid, hb + j * 9, 4);
            if (mid < nid) ids.push_back(mid);
        }
        sort(ids.begin(), ids.end());
        for (size_t z = 0; z < ids.size(); ++z)
            if (z == 0 || ids[z] != ids[z - 1]) ++w.nReads[ids[z]];
    }
}

// ---------- per-read helpers ----------
// Kept hits of one read: one per marker. Returns false when there is none.
static bool link_read_hits(const u8* hb, u32 nh, u32 rlen, const LinkCtx& C, LinkScratch& sc) {
    vector<LinkHit>& hs = sc.hs;
    hs.clear();
    for (u32 j = 0; j < nh; ++j) {
        u32 mid = 0, off = 0; u8 dir;
        memcpy(&mid, hb + j * 9, 4);
        memcpy(&off, hb + j * 9 + 4, 4);
        dir = hb[j * 9 + 8];
        if (mid >= C.giOf.size()) continue;
        u32 gi = C.giOf[mid];
        if (gi == NONE32) continue;
        i32 st = dir ? (i32)C.gpos[gi] + C.k + (i32)off - (i32)rlen : (i32)C.gpos[gi] - (i32)off;
        u32 f = dir ? rlen - off - (u32)C.k : off;     // offset measured in contig orientation
        hs.push_back({gi, st, f});
    }
    if (hs.empty()) return false;
    sort(hs.begin(), hs.end(), [](const LinkHit& x, const LinkHit& y){ return x.gi < y.gi; });
    return true;
}

// Hits of one read on one contig whose implied alignment starts agree with
// the median start; one hit per marker. Fills kept (in marker order) and st0.
static void link_kept_hits(const vector<LinkHit>& hs, size_t i, size_t j, u32 rlen,
                           const LinkCtx& C, vector<i32>& sts, vector<LinkHit>& kept,
                           i32& st0, u64& nDrop) {
    sts.clear();
    for (size_t z = i; z < j; ++z) sts.push_back(hs[z].st);
    size_t mid = sts.size() / 2;
    nth_element(sts.begin(), sts.begin() + mid, sts.end());
    st0 = sts[mid];
    double tol = C.tolAbs + C.tolFrac * (double)rlen;
    kept.clear();
    for (size_t z = i; z < j; ++z) {
        if ((double)(hs[z].st > st0 ? hs[z].st - st0 : st0 - hs[z].st) > tol) { ++nDrop; continue; }
        if (!kept.empty() && kept.back().gi == hs[z].gi) continue;
        kept.push_back(hs[z]);
    }
}

// Drops the hits that stand alone, i.e. have no other hit of the same read
// within C.iso bp on the contig. A read k-mer that differs from its template
// by one or two errors now and then equals an unrelated marker; such chance
// hits are isolated along the read (the true hits of a read lie a few hundred
// bp apart) and carry no linkage.
static void link_drop_isolated(const LinkCtx& C, vector<LinkHit>& kept, u64& nIso) {
    const size_t n = kept.size();
    if (n == 0 || C.iso <= 0) return;
    if (n == 1) { kept.clear(); ++nIso; return; }
    size_t w = 0;
    for (size_t z = 0; z < n; ++z) {
        i64 p = (i64)C.gpos[kept[z].gi];
        bool near = (z > 0 && p - (i64)C.gpos[kept[z - 1].gi] <= C.iso) ||
                    (z + 1 < n && (i64)C.gpos[kept[z + 1].gi] - p <= C.iso);
        if (near) kept[w++] = kept[z]; else ++nIso;
    }
    kept.resize(w);
}

// Splits of contig c whose whole window lies inside a read starting at st0:
// the range [sA, sB], empty when sA > sB.
static void link_capable_range(const LinkCtx& C, u32 c, i32 st0, u32 rlen, i32& sA, i32& sB) {
    i64 slack = (i64)(C.capAbs + C.capFrac * (double)rlen);
    i64 rs = (i64)st0 - slack, re = (i64)st0 + (i64)rlen + slack - C.k;
    i64 lo = C.cstart[c], hi = (i64)C.cend[c];      // splits: [cstart, cend - 1]
    while (lo < hi) {                               // first split whose window starts at or after rs
        i64 m = (lo + hi) / 2;
        if ((i64)C.gpos[C.lw[m]] < rs) lo = m + 1; else hi = m;
    }
    i64 a = lo;
    hi = (i64)C.cend[c];
    while (lo < hi) {                               // first split whose window ends after re
        i64 m = (lo + hi) / 2;
        if ((i64)C.gpos[C.rw[m]] + C.k <= re) lo = m + 1; else hi = m;
    }
    sA = (i32)a;
    sB = (i32)(lo - 1);
}

// Status of every split whose window holds a hit of one read on one contig:
// bit 0 when the read supports a marker left of the split, bit 1 when it
// supports one right of it. Returns false when no capable split is affected;
// a0 is the first split described by status.
static bool link_split_status(const LinkHit* first, const LinkHit* last, const LinkCtx& C,
                              i32 sA, i32 sB, vector<u8>& status, i32& a0) {
    u32 g1 = first->gi, gm = (last - 1)->gi;
    i64 lo = (i64)g1 - C.W, hi = (i64)gm + C.W - 1;
    if ((i64)C.down[g1] - 1 > lo) lo = (i64)C.down[g1] - 1;
    if ((i64)C.up[gm] < hi) hi = C.up[gm];
    if (lo < sA) lo = sA;
    if (hi > sB) hi = sB;
    a0 = (i32)lo;
    status.clear();
    if (lo > hi) return false;
    status.assign((size_t)(hi - lo + 1), 0);
    for (const LinkHit* h = first; h != last; ++h) {
        i64 g = h->gi, sLast = g + C.W - 1, sFirst = g - C.W;
        if ((i64)C.up[g] < sLast) sLast = C.up[g];
        if ((i64)C.down[g] - 1 > sFirst) sFirst = (i64)C.down[g] - 1;
        for (i64 s = (lo > g ? lo : g); s <= sLast && s <= hi; ++s) status[(size_t)(s - lo)] |= 1;
        for (i64 s = (sFirst < lo ? lo : sFirst); s < g && s <= hi; ++s) status[(size_t)(s - lo)] |= 2;
    }
    return true;
}

// ---------- pass 2: per-split window statistics ----------
struct LinkWorkerT {
    std::mutex mtx; std::condition_variable cv; std::deque<std::pair<string, u32>> q; bool stop = false;
    std::thread th;
    vector<i32> dT, dB, dL, dR, dZ;  // dZ: capable reads hitting no marker of the window
    vector<i32> dCov;                // home blocks whose span covers a marker
    u64 nRecs = 0, nLinked = 0, nDrop = 0, nIso = 0;
    LinkScratch sc;
};

// Markers between the first and the last hit of a home block: the stretch of
// the contig the read follows, [a, b) in kept-marker index.
static void link_block_span(const LinkCtx& C, const vector<LinkHit>& kept, u32& a, u32& b) {
    u32 g1 = kept.front().gi, g2 = kept.back().gi;
    a = (u32)(lower_bound(C.gpos.begin() + C.cstart[C.gcontig[g1]], C.gpos.begin() + C.cend[C.gcontig[g1]] + 1,
                          C.gpos[g1]) - C.gpos.begin());
    b = (u32)(upper_bound(C.gpos.begin() + C.cstart[C.gcontig[g2]], C.gpos.begin() + C.cend[C.gcontig[g2]] + 1,
                          C.gpos[g2]) - C.gpos.begin());
}

static inline void link_bump(vector<i32>& d, i32 a, i32 b) {
    d[(size_t)a] += 1;
    d[(size_t)b + 1] -= 1;
}

static void link_process(LinkWorkerT& w, const string& data, u32, const LinkCtx& C) {
    vector<LinkHit>& hs = w.sc.hs;
    vector<LinkHit>& kept = w.sc.kept;
    vector<i32>& sts = w.sc.sts;
    vector<u8>& status = w.sc.status;
    size_t p = 0;
    while (p + 12 <= data.size()) {
        u32 rlen = 0, nh = 0;
        memcpy(&rlen, data.data() + p + 4, 4);
        memcpy(&nh, data.data() + p + 8, 4);
        p += 12;
        const u8* hb = (const u8*)data.data() + p;
        p += (size_t)nh * 9;
        ++w.nRecs;
        if (nh == 0 || !link_read_hits(hb, nh, rlen, C, w.sc)) continue;
        size_t i = 0;
        while (i < hs.size()) {
            u32 c = C.gcontig[hs[i].gi];
            size_t j = i;
            while (j < hs.size() && C.gcontig[hs[j].gi] == c) ++j;
            i32 st0 = 0;
            link_kept_hits(hs, i, j, rlen, C, sts, kept, st0, w.nDrop);
            link_drop_isolated(C, kept, w.nIso);
            if (!kept.empty()) {
                u32 ba = 0, bb = 0;
                link_block_span(C, kept, ba, bb);
                ++w.dCov[ba]; --w.dCov[bb];
                i32 sA = 0, sB = -1, a0 = 0;
                link_capable_range(C, c, st0, rlen, sA, sB);
                if (sA <= sB && link_split_status(kept.data(), kept.data() + kept.size(), C, sA, sB, status, a0)) {
                    // one range update per run of equal status
                    size_t z = 0, n = status.size();
                    while (z < n) {
                        size_t y = z;
                        u8 st = status[z];
                        while (y < n && status[y] == st) ++y;
                        i32 sa = a0 + (i32)z, sb = a0 + (i32)y - 1;
                        if (st) {
                            link_bump(w.dT, sa, sb);
                            if (st == 3) link_bump(w.dB, sa, sb);
                            else if (st == 1) link_bump(w.dL, sa, sb);
                            else link_bump(w.dR, sa, sb);
                        } else link_bump(w.dZ, sa, sb);
                        z = y;
                    }
                    ++w.nLinked;
                }
            }
            i = j;
        }
    }
}

struct LinkTables {
    vector<i32> T, B, L, R, Z, cov;
    u64 nRecs = 0, nLinked = 0, nDrop = 0, nIso = 0;
};

static bool link_pass(const string& evPath, const LinkCtx& C, int nThreads, LinkTables& out) {
    FILE* ev = open_evidence(evPath, C.k);
    if (!ev) return false;
    const u32 nG = C.nG();
    if (nThreads < 1) nThreads = 1;
    vector<std::unique_ptr<LinkWorkerT>> ws(nThreads);
    for (auto& w : ws) {
        w = std::make_unique<LinkWorkerT>();
        w->dT.assign((size_t)nG + 1, 0); w->dB.assign((size_t)nG + 1, 0);
        w->dL.assign((size_t)nG + 1, 0); w->dR.assign((size_t)nG + 1, 0);
        w->dZ.assign((size_t)nG + 1, 0); w->dCov.assign((size_t)nG + 1, 0);
    }
    evidence_map(ev, ws, [&](LinkWorkerT& w, const string& d, u32 n) { link_process(w, d, n, C); });
    fclose(ev);
    vector<i64> D((size_t)nG + 1, 0);
    auto collect = [&](vector<i32> LinkWorkerT::* member, vector<i32>& dst) {
        std::fill(D.begin(), D.end(), 0);
        for (auto& w : ws) { const vector<i32>& d = w.get()->*member; for (u32 s = 0; s <= nG; ++s) D[s] += d[s]; }
        dst.assign(nG, 0);
        i64 acc = 0;
        for (u32 s = 0; s < nG; ++s) { acc += D[s]; dst[s] = (i32)acc; }
    };
    collect(&LinkWorkerT::dT, out.T);
    collect(&LinkWorkerT::dB, out.B);
    collect(&LinkWorkerT::dL, out.L);
    collect(&LinkWorkerT::dR, out.R);
    collect(&LinkWorkerT::dZ, out.Z);
    collect(&LinkWorkerT::dCov, out.cov);
    for (auto& w : ws) { out.nRecs += w->nRecs; out.nLinked += w->nLinked; out.nDrop += w->nDrop; out.nIso += w->nIso; }
    return true;
}

// ---------- final pass: the bridge P-value with the rates of the actual reads ----------
// The reads of a library differ in accuracy and the markers in how easily
// they are hit, so the bridge rate is not one number. Read r bridges the
// window of split s with its own probability b(r, s). It is the posterior
// predictive probability given the hits of the read at the markers outside
// the window (markers hit / markers between its first and last hit), under a
// Beta prior with the mean and variance of the library; the markers of the
// window enter with their own hit rates (reads hitting / reads covering).
// Given these rates the bridges over the T test reads of a split form a
// Poisson binomial whose lower tail is the P-value of the split. The reads of
// poor accuracy or the hard markers are thus allowed for where they occur,
// and the test stays valid for a library of mixed accuracy.
static const int LINK_KMAX = 40;     // bridge counts whose probabilities are kept per split

// E[(1 - p)^x] for p ~ Beta(a, b)
static double beta_miss(double a, double b, double x) {
    if (x <= 0.0) return 1.0;
    return exp(lgamma(a + b) + lgamma(b + x) - lgamma(b) - lgamma(a + b + x));
}

struct DpWorkerT {
    std::thread th;
    vector<u8> own;                  // contigs handled by this worker
    vector<i32> loc;                 // split -> index in F, NONE32 when another worker has it
    vector<double> F, qSum;          // per split: coefficients 0..K, sum of the bridge rates
    vector<i32> cnt;
    const LinkCtx* C = nullptr;
    const vector<double>* hardSum = nullptr;   // prefix sums of the marker hit rates relative to the mean
    double a0 = 1.0, b0 = 1.0;       // Beta prior of the hit rate of a read
};

static void dp_process(DpWorkerT& w, const string& data, u32) {
    const LinkCtx& C = *w.C;
    const vector<double>& hs = *w.hardSum;
    const int K = LINK_KMAX;
    LinkScratch sc;
    vector<LinkHit>& hits = sc.hs;
    vector<LinkHit>& kept = sc.kept;
    vector<i32>& sts = sc.sts;
    vector<u8>& status = sc.status;
    u64 nDrop = 0, nIso = 0;
    size_t p = 0;
    while (p + 12 <= data.size()) {
        u32 rlen = 0, nh = 0;
        memcpy(&rlen, data.data() + p + 4, 4);
        memcpy(&nh, data.data() + p + 8, 4);
        p += 12;
        const u8* hb = (const u8*)data.data() + p;
        p += (size_t)nh * 9;
        if (nh == 0 || !link_read_hits(hb, nh, rlen, C, sc)) continue;
        size_t i = 0;
        while (i < hits.size()) {
            u32 c = C.gcontig[hits[i].gi];
            size_t j = i;
            while (j < hits.size() && C.gcontig[hits[j].gi] == c) ++j;
            if (c < w.own.size() && w.own[c]) {
                i32 st0 = 0;
                link_kept_hits(hits, i, j, rlen, C, sts, kept, st0, nDrop);
                link_drop_isolated(C, kept, nIso);
                if (!kept.empty()) {
                    u32 ba = 0, bb = 0;
                    link_block_span(C, kept, ba, bb);
                    i32 sA = 0, sB = -1, a0 = 0;
                    link_capable_range(C, c, st0, rlen, sA, sB);
                    if (sA <= sB && link_split_status(kept.data(), kept.data() + kept.size(), C, sA, sB, status, a0)) {
                        size_t z = 0, n = status.size();
                        while (z < n) {
                            size_t y = z;
                            u8 st = status[z];
                            while (y < n && status[y] == st) ++y;
                            if (st) {
                                for (i32 s = a0 + (i32)z; s < a0 + (i32)y; ++s) {
                                    u32 lw = C.lw[s], rw = C.rw[s];
                                    // markers of the window inside the block, and the read's hits on them
                                    size_t ha = lower_bound(kept.begin(), kept.end(), lw, [](const LinkHit& h, u32 g){ return h.gi < g; }) - kept.begin();
                                    size_t hb2 = upper_bound(kept.begin(), kept.end(), rw, [](u32 g, const LinkHit& h){ return g < h.gi; }) - kept.begin();
                                    u32 inWin = (rw >= lw && rw >= ba && lw < bb) ? (std::min(rw + 1, bb) - std::max(lw, ba)) : 0;
                                    double mOut = (double)(bb - ba) - (double)inWin, hOut = (double)kept.size() - (double)(hb2 - ha);
                                    double a = w.a0 + hOut, b = w.b0 + (mOut - hOut);
                                    double eL = beta_miss(a, b, hs[s + 1] - hs[lw]), eR = beta_miss(a, b, hs[rw + 1] - hs[s + 1]);
                                    double br = (1.0 - eL - eR + beta_miss(a, b, hs[rw + 1] - hs[lw])) / (1.0 - beta_miss(a, b, hs[rw + 1] - hs[lw]));
                                    i32 L = w.loc[s];
                                    double* f = w.F.data() + (size_t)L * (K + 1);
                                    int top = w.cnt[L] + 1;
                                    if (top > K) top = K;
                                    for (int t = top; t >= 1; --t) f[t] = f[t - 1] * br + f[t] * (1.0 - br);
                                    f[0] *= 1.0 - br;
                                    ++w.cnt[L]; w.qSum[L] += br;
                                }
                            }
                            z = y;
                        }
                    }
                }
            }
            i = j;
        }
    }
}

// Runs the final pass; F holds LINK_KMAX + 1 coefficients per split, qSum the
// sum of the bridge rates of its test reads.
static bool link_pass_dp(const string& evPath, const LinkCtx& C, int nThreads, const LinkTables& tab,
                         const vector<u32>& support, double pMean, double pVar,
                         vector<double>& F, vector<double>& qSum) {
    const u32 nG = C.nG();
    const int K = LINK_KMAX;
    const double prior = 6.0;
    vector<double> hard(nG, 1.0);    // hit rate of a marker relative to the mean
    for (u32 g = 0; g < nG; ++g) if (tab.cov[g] > 0) {
        double r = ((double)support[g] + prior * pMean) / ((double)tab.cov[g] + prior);
        hard[g] = std::min(1.25, std::max(0.25, r / pMean));
    }
    vector<double> hardSum(nG + 1, 0.0);
    for (u32 g = 0; g < nG; ++g) hardSum[g + 1] = hardSum[g] + hard[g];
    // Beta prior of the hit rate of a read: the mean and variance of the library
    double conc = pMean * (1.0 - pMean) / std::max(pVar, 1e-7) - 1.0;
    if (conc < 1.0) conc = 1.0;
    if (conc > 10000.0) conc = 10000.0;      // a library of uniform accuracy: every read has the mean
    if (getenv("HSK_DEBUG")) {
        vector<double> cv;
        for (u32 g = 0; g < nG; ++g) cv.push_back(tab.cov[g]);
        sort(cv.begin(), cv.end());
        sort(hard.begin(), hard.end());
        fprintf(stderr, "[hsk] debug: prior a=%.2f b=%.2f | hard q05=%.3f q50=%.3f q95=%.3f | cov q05=%g q50=%g q95=%g\n",
                pMean * conc, (1.0 - pMean) * conc, hard[nG / 20], hard[nG / 2], hard[19 * nG / 20], cv[nG / 20], cv[nG / 2], cv[19 * nG / 20]);
    }
    vector<u32> contigs;
    for (u32 c = 0; c < C.nContigs(); ++c) if (C.cend[c] != NONE32) contigs.push_back(c);
    if (nThreads < 1) nThreads = 1;
    if ((size_t)nThreads > contigs.size()) nThreads = (int)contigs.size();
    vector<std::unique_ptr<DpWorkerT>> ws(nThreads);
    for (int t = 0; t < nThreads; ++t) {
        DpWorkerT* w = (ws[t] = std::make_unique<DpWorkerT>()).get();
        w->C = &C; w->hardSum = &hardSum; w->a0 = pMean * conc; w->b0 = (1.0 - pMean) * conc;
        w->own.assign(C.nContigs(), 0); w->loc.assign(nG, NONE32);
        i32 nLocal = 0;
        for (size_t i = t; i < contigs.size(); i += nThreads) {
            u32 c = contigs[i];
            w->own[c] = 1;
            for (u32 s = C.cstart[c]; s < C.cend[c]; ++s) w->loc[s] = nLocal++;
        }
        w->F.assign((size_t)nLocal * (K + 1), 0.0);
        for (i32 L = 0; L < nLocal; ++L) w->F[(size_t)L * (K + 1)] = 1.0;
        w->qSum.assign(nLocal, 0.0); w->cnt.assign(nLocal, 0);
        w->th = std::thread([w, &evPath, &C]() {
            FILE* ev = open_evidence(evPath, C.k);
            if (!ev) return;
            u64 n = 0;
            run_evidence_producer(ev, [&](string& batch, u32 nrec) { dp_process(*w, batch, nrec); }, n);
            fclose(ev);
        });
    }
    for (auto& w : ws) w->th.join();
    F.assign((size_t)nG * (K + 1), 0.0);       // no test read: no bridge possible
    qSum.assign(nG, 0.0);
    for (auto& w : ws)
        for (u32 s = 0; s < nG; ++s) if (w->loc[s] != NONE32) {
            i32 L = w->loc[s];
            for (int t = 0; t <= K; ++t) F[(size_t)s * (K + 1) + t] = w->F[(size_t)L * (K + 1) + t];
            qSum[s] = w->qSum[L];
        }
    return true;
}

static int cmd_link(int argc, char** argv){
    string markerPath, evPath, outCand, outKept, outUncall, outUnsup, outSplits, outCalib, statsPath;
    string windowOpt = "auto", spanOpt = "auto";
    int k = 21, threads = 4, unsupMinRun = 3, isoDist = 5000;
    double cnMax = 3.0, candP = 1e-2, alpha = 1e-6, maxFrac = 0.5;
    double tolAbs = 20.0, tolFrac = 0.075, capAbs = 0.0, capFrac = 0.0;
    for (int i = 2; i < argc; ++i) {
        string a = argv[i];
        auto nxt = [&]() -> string { if (i + 1 >= argc) { fprintf(stderr, "[hsk] missing value for %s\n", a.c_str()); exit(2);} return string(argv[++i]); };
        if (a == "--markers") markerPath = nxt();
        else if (a == "--evidence") evPath = nxt();
        else if (a == "--k") k = stoi(nxt());
        else if (a == "--window") windowOpt = nxt();
        else if (a == "--window-span") spanOpt = nxt();
        else if (a == "--cn-max") cnMax = stod(nxt());
        else if (a == "--cand-p") candP = stod(nxt());
        else if (a == "--alpha") alpha = stod(nxt());
        else if (a == "--max-frac") maxFrac = stod(nxt());
        else if (a == "--tol-abs") tolAbs = stod(nxt());
        else if (a == "--tol-frac") tolFrac = stod(nxt());
        else if (a == "--cap-abs") capAbs = stod(nxt());
        else if (a == "--cap-frac") capFrac = stod(nxt());
        else if (a == "--iso-dist") isoDist = stoi(nxt());
        else if (a == "--unsup-min-run") unsupMinRun = stoi(nxt());
        else if (a == "--out-cand") outCand = nxt();
        else if (a == "--out-kept") outKept = nxt();
        else if (a == "--out-uncallable") outUncall = nxt();
        else if (a == "--out-unsupported") outUnsup = nxt();
        else if (a == "--out-splits") outSplits = nxt();
        else if (a == "--out-calib") outCalib = nxt();
        else if (a == "--stats") statsPath = nxt();
        else if (a == "--threads") threads = stoi(nxt());
        else { fprintf(stderr, "[hsk] unknown arg %s\n", a.c_str()); return 2; }
    }
    if (markerPath.empty() || evPath.empty() || outCand.empty() || outKept.empty() || statsPath.empty()) { usage(); return 2; }

    // 1. markers, ordered by haplotype / contig / position
    vector<LinkMarker> M;
    if (!link_load_markers(markerPath, M)) return 1;
    sort(M.begin(), M.end(), [](const LinkMarker& x, const LinkMarker& y){
        if (x.side != y.side) return x.side < y.side;
        if (x.cid != y.cid) return x.cid < y.cid;
        if (x.pos != y.pos) return x.pos < y.pos;
        return x.mid < y.mid;
    });
    const u32 nmk = (u32)M.size();
    if (nmk < 3) { fprintf(stderr, "[hsk] too few markers (%u)\n", nmk); return 1; }
    u32 nId = 0;
    for (auto& m : M) nId = max(nId, m.mid + 1);
    vector<u32> contigOf(nmk);
    for (u32 i = 0; i < nmk; ++i) {
        if (i == 0 || M[i].side != M[i-1].side || M[i].cid != M[i-1].cid) contigOf[i] = i ? contigOf[i-1] + 1 : 0;
        else contigOf[i] = contigOf[i-1];
    }

    // 2. read support per marker
    vector<u32> support(nId, 0);
    u64 nRecs = 0, sumRlen = 0;
    {
        FILE* ev = open_evidence(evPath, k);
        if (!ev) return 1;
        if (threads < 1) threads = 1;
        vector<std::unique_ptr<SupWorkerT>> ws(threads);
        for (auto& w : ws) { w = std::make_unique<SupWorkerT>(); w->nReads.assign(nId, 0); }
        evidence_map(ev, ws, [&](SupWorkerT& w, const string& d, u32 n) { sup_process(w, d, nId); });
        fclose(ev);
        for (auto& w : ws) {
            nRecs += w->nRecs; sumRlen += w->sumRlen;
            for (u32 i = 0; i < nId; ++i) support[i] += w->nReads[i];
        }
    }
    double meanRlen = nRecs ? (double)sumRlen / (double)nRecs : 0.0;
    vector<u32> supPos;
    for (u32 i = 0; i < nmk; ++i) if (support[M[i].mid] > 0) supPos.push_back(support[M[i].mid]);
    if (supPos.empty()) { fprintf(stderr, "[hsk] no marker has read support\n"); return 1; }
    nth_element(supPos.begin(), supPos.begin() + supPos.size() / 2, supPos.end());
    u32 medSup = supPos[supPos.size() / 2];

    // 3. keep markers that are supported and not over-represented (repeats)
    LinkCtx C; C.k = k; C.W = 1; C.span = 0;
    C.tolAbs = tolAbs; C.tolFrac = tolFrac; C.capAbs = capAbs; C.capFrac = capFrac; C.iso = isoDist;
    C.giOf.assign(nId, NONE32);
    for (u32 i = 0; i < nmk; ++i) if (i == 0 || contigOf[i] != contigOf[i-1]) C.cname.push_back(M[i].cname);
    vector<u32> keptMid, supportKept;
    struct UnsupRun { u32 contig, first, last, n; };
    vector<UnsupRun> unsup;
    u64 nZero = 0, nHigh = 0;
    u32 runFirst = NONE32, runLast = 0, runN = 0;
    auto closeRun = [&]() {
        if (runFirst != NONE32 && runN >= (u32)max(1, unsupMinRun))
            unsup.push_back({contigOf[runFirst], M[runFirst].pos, M[runLast].pos, runN});
        runFirst = NONE32; runN = 0;
    };
    for (u32 i = 0; i < nmk; ++i) {
        u32 mid = M[i].mid;
        if (i > 0 && contigOf[i] != contigOf[i-1]) closeRun();
        if (support[mid] == 0) {
            ++nZero;
            if (runFirst == NONE32) runFirst = i;
            runLast = i; ++runN;
            continue;
        }
        closeRun();
        if ((double)support[mid] > cnMax * (double)medSup) { ++nHigh; continue; }
        C.giOf[mid] = C.nG();
        C.gpos.push_back(M[i].pos); C.gcontig.push_back(contigOf[i]);
        keptMid.push_back(mid); supportKept.push_back(support[mid]);
    }
    closeRun();
    C.cstart.assign(C.nContigs(), NONE32); C.cend.assign(C.nContigs(), NONE32);
    for (u32 g = 0; g < C.nG(); ++g) {
        u32 c = C.gcontig[g];
        if (C.cstart[c] == NONE32) C.cstart[c] = g;
        C.cend[c] = g;
    }
    fprintf(stderr, "[hsk] link: markers=%u kept=%zu zero_support=%llu high_copy=%llu median_support=%u\n",
            nmk, C.gpos.size(), (unsigned long long)nZero, (unsigned long long)nHigh, medSup);
    if (C.nG() < 3) { fprintf(stderr, "[hsk] too few kept markers\n"); return 1; }

    // 4. window statistics. With one marker on each side the tables give the
    //    per-site hit rate, which sets the window: enough markers per side
    //    that a read supporting one side supports the other side as well 95%
    //    of the time. The span keeps the window inside a typical read where
    //    markers are sparse.
    const u32 nG = C.nG();
    vector<u32> gaps;
    for (u32 c = 0; c < C.nContigs(); ++c)
        if (C.cend[c] != NONE32)
            for (u32 g = C.cstart[c] + 1; g <= C.cend[c]; ++g) gaps.push_back(C.gpos[g] - C.gpos[g-1]);
    u32 medGap = 0;
    if (!gaps.empty()) { nth_element(gaps.begin(), gaps.begin() + gaps.size() / 2, gaps.end()); medGap = gaps[gaps.size() / 2]; }
    link_build_windows(C);
    LinkTables t1;
    if (!link_pass(evPath, C, threads, t1)) return 1;
    i64 sB = 0, sL = 0, sR = 0, sZ = 0;
    for (u32 s = 0; s < nG; ++s) { sB += t1.B[s]; sL += t1.L[s]; sR += t1.R[s]; sZ += t1.Z[s]; }
    double pSite = (2 * sB + sL + sR) ? (double)(2 * sB) / (double)(2 * sB + sL + sR) : 0.5;
    if (pSite < 0.02) pSite = 0.02;
    if (pSite > 0.995) pSite = 0.995;
    int W = 1;
    if (windowOpt != "auto") W = max(1, stoi(windowOpt));
    else {
        double r = 0.0; W = 0;
        do { ++W; r = 1.0 - pow(1.0 - pSite, (double)W); } while (r < 0.95 && W < 64);
    }
    int span = 0;
    if (spanOpt != "auto") span = max(0, stoi(spanOpt));
    else if (meanRlen > 0) span = (int)(0.25 * meanRlen);
    C.W = W; C.span = span;
    link_build_windows(C);
    LinkTables* tab = &t1;
    LinkTables t2;
    if (W != 1 || span > 0) { if (!link_pass(evPath, C, threads, t2)) return 1; tab = &t2; }
    fprintf(stderr, "[hsk] link: p_site=%.4f window=%d span=%d reads=%llu\n",
            pSite, W, span, (unsigned long long)tab->nRecs);

    // 5. bridge rate of every test read of every split, and the Poisson
    //    binomial of the bridges it implies
    vector<double> F, qSum;
    {   // variance of the hit rate over the reads: P(both markers hit) - mean^2
        double m2 = (sB + sL + sR) ? (double)sB / (double)(sB + sL + sR) : pSite * pSite;
        link_pass_dp(evPath, C, threads, *tab, supportKept, pSite, m2 - pSite * pSite, F, qSum);
    }
    const int KMAX = LINK_KMAX;
    auto splitQ = [&](u64 s) { return tab->T[s] > 0 ? qSum[s] / (double)tab->T[s] : 0.0; };
    // P(B <= b): 1 when b is beyond the coefficients kept (never significant)
    auto splitTail = [&](u64 s, int b) {
        if (b < 0) return 0.0;
        if (b > KMAX) return 1.0;
        double sum = 0.0;
        for (int t = 0; t <= b; ++t) sum += F[(size_t)s * (KMAX + 1) + t];
        return sum > 1.0 ? 1.0 : sum;
    };
    // a split is callable when a complete loss of its bridges would be significant
    auto splitCallable = [&](u64 s) { return tab->T[s] > 0 && F[(size_t)s * (KMAX + 1)] <= alpha; };
    u64 nTest = 0, bpTest = 0, nAnyT = 0;
    i64 obsB = 0, obsT = 0;      // bridges over full windows, to check the model
    double sumModelQ = 0.0;
    for (u32 c = 0; c < C.nContigs(); ++c) {
        if (C.cend[c] == NONE32) continue;
        for (u64 s = C.cstart[c]; s < C.cend[c]; ++s) {
            ++nTest; bpTest += C.gpos[s + 1] - C.gpos[s];
            if (tab->T[s] > 0) ++nAnyT;
            if (C.rw[s] - C.lw[s] + 1 == 2 * (u32)W && tab->T[s] >= 8) {
                obsB += tab->B[s]; obsT += tab->T[s]; sumModelQ += splitQ(s) * tab->T[s];
            }
        }
    }
    double qObs = obsT ? (double)obsB / (double)obsT : 0.0;
    double qModel = obsT ? sumModelQ / (double)obsT : 0.0;

    // 6. outputs
    gzFile kg = gzopen(outKept.c_str(), "wb");
    gzprintf(kg, "marker_id\tcontig\tpos\tn_reads\tgi\n");
    for (u32 g = 0; g < nG; ++g)
        gzprintf(kg, "%u\t%s\t%u\t%u\t%u\n", keptMid[g], C.cname[C.gcontig[g]].c_str(), C.gpos[g], supportKept[g], g);
    gzclose(kg);
    gzFile us = outUnsup.empty() ? nullptr : gzopen(outUnsup.c_str(), "wb");
    if (us) {
        gzprintf(us, "contig\tstart\tend\tn_markers\n");
        for (auto& u : unsup) gzprintf(us, "%s\t%u\t%u\t%u\n", C.cname[u.contig].c_str(), u.first, u.last, u.n);
        gzclose(us);
    }
    const char* hdr = "split\tcontig\tmarker_left\tmarker_right\tpos_left\tpos_right\tnL\tnR\tT\tB\tLO\tRO\tfrac\tq\tpval";
    // the split table also carries the model's probability of losing 1, 2 and 3
    // bridges, to check the model against the data split by split
    const char* rowS = "%llu\t%s\t%u\t%u\t%u\t%u\t%d\t%d\t%d\t%d\t%d\t%d\t%.4f\t%.5f\t%.3g\t%.3g\t%.3g\t%.3g\n";
    gzFile oc = gzopen(outCand.c_str(), "wb");
    gzprintf(oc, "%s\n", hdr);
    gzFile os = outSplits.empty() ? nullptr : gzopen(outSplits.c_str(), "wb");
    if (os) gzprintf(os, "%s\tp1\tp2\tp3\n", hdr);
    gzFile ou = outUncall.empty() ? nullptr : gzopen(outUncall.c_str(), "wb");
    if (ou) gzprintf(ou, "contig\tstart\tend\tn_splits\tmax_T\n");
    u64 nCallable = 0, bpCallable = 0, nCand = 0, nUncall = 0;
    for (u32 c = 0; c < C.nContigs(); ++c) {
        if (C.cend[c] == NONE32) continue;
        u64 runA = EMPTY, runB = 0; int runMaxT = 0;
        for (u64 s = C.cstart[c]; s < C.cend[c]; ++s) {
            int T = tab->T[s], B = tab->B[s];
            int nL = (int)(s - C.lw[s] + 1), nR = (int)(C.rw[s] - s);
            if (splitCallable(s)) {
                ++nCallable; bpCallable += C.gpos[s + 1] - C.gpos[s];
                if (runA != EMPTY) {
                    ++nUncall;
                    if (ou) gzprintf(ou, "%s\t%u\t%u\t%llu\t%d\n", C.cname[c].c_str(), C.gpos[runA], C.gpos[runB + 1], (unsigned long long)(runB - runA + 1), runMaxT);
                    runA = EMPTY;
                }
            } else {
                if (runA == EMPTY) { runA = s; runMaxT = 0; }
                runB = s;
                if (T > runMaxT) runMaxT = T;
            }
            double pv = 1.0, q = splitQ(s);
            if (T > 0) {
                pv = splitTail(s, B);
                if (os)
                    gzprintf(os, rowS, (unsigned long long)s, C.cname[c].c_str(), keptMid[s], keptMid[s + 1], C.gpos[s], C.gpos[s + 1], nL, nR, T, B, tab->L[s], tab->R[s], (double)B / (double)T, q, pv,
                             splitTail(s, T - 1), splitTail(s, T - 2), splitTail(s, T - 3));
                if (pv <= candP && (double)B <= maxFrac * (double)T) {
                    ++nCand;
                    gzprintf(oc, "%llu\t%s\t%u\t%u\t%u\t%u\t%d\t%d\t%d\t%d\t%d\t%d\t%.4f\t%.5f\t%.3g\n", (unsigned long long)s, C.cname[c].c_str(), keptMid[s], keptMid[s + 1], C.gpos[s], C.gpos[s + 1], nL, nR, T, B, tab->L[s], tab->R[s], (double)B / (double)T, q, pv);
                }
            }
        }
        if (runA != EMPTY) {
            ++nUncall;
            if (ou) gzprintf(ou, "%s\t%u\t%u\t%llu\t%d\n", C.cname[c].c_str(), C.gpos[runA], C.gpos[runB + 1], (unsigned long long)(runB - runA + 1), runMaxT);
        }
    }
    gzclose(oc);
    if (os) gzclose(os);
    if (ou) gzclose(ou);
    // 7. model check: bridges lost against the expectation of the model
    //    Away from the features of the assembly the null holds, so the splits
    //    that lose k bridges should be as many as the model expects. Counted
    //    per number of test reads, in callable splits that lie clear of every
    //    split with P <= 1e-2 (the neighbourhood of a junction or of a fault of
    //    the assembly), this shows whether the test is calibrated for this
    //    library and where it loses power.
    if (!outCalib.empty()) {
        const int CT = 60, CK = 8, NEAR = 25;
        vector<u64> calN(CT + 1, 0), calObs((size_t)(CT + 1) * CK, 0);
        vector<double> calExp((size_t)(CT + 1) * CK, 0.0);
        vector<double> pv;
        vector<u8> feat;
        vector<i32> since;
        for (u32 c = 0; c < C.nContigs(); ++c) {
            if (C.cend[c] == NONE32) continue;
            const u32 n = C.cend[c] - C.cstart[c];
            pv.assign(n, 2.0); feat.assign(n, 0);
            for (u32 i = 0; i < n; ++i) {
                u64 s = C.cstart[c] + i;
                if (tab->T[s] > 0) { pv[i] = splitTail(s, tab->B[s]); if (pv[i] <= 1e-2) feat[i] = 1; }
            }
            since.assign(n, 0);
            i64 d = 1 << 30;
            for (u32 i = 0; i < n; ++i) { if (feat[i]) d = 0; since[i] = (i32)std::min<i64>(d, 1 << 29); ++d; }
            d = 1 << 30;
            for (i64 i = (i64)n - 1; i >= 0; --i) { if (feat[i]) d = 0; since[i] = (i32)std::min<i64>(since[i], d); ++d; }
            for (u32 i = 0; i < n; ++i) {
                if (since[i] <= NEAR) continue;
                u64 s = C.cstart[c] + i;
                int T = tab->T[s];
                if (T <= 0 || !splitCallable(s)) continue;
                int bin = T < CT ? T : CT;
                ++calN[bin];
                for (int k = 1; k <= CK; ++k) {
                    int b = T - k;
                    if (b < 0) break;
                    if (tab->B[s] <= b) ++calObs[(size_t)bin * CK + k - 1];
                    calExp[(size_t)bin * CK + k - 1] += splitTail(s, b);
                }
            }
        }
        FILE* f = fopen(outCalib.c_str(), "w");
        if (f) {
            fprintf(f, "test_reads\tn");
            for (int k = 1; k <= CK; ++k) fprintf(f, "\tobs_%dloss\texp_%dloss", k, k);
            fprintf(f, "\n");
            for (int bin = 1; bin <= CT; ++bin) {
                if (!calN[bin]) continue;
                fprintf(f, "%s\t%llu", bin < CT ? std::to_string(bin).c_str() : "60+", (unsigned long long)calN[bin]);
                for (int k = 0; k < CK; ++k)
                    fprintf(f, "\t%llu\t%.1f", (unsigned long long)calObs[(size_t)bin * CK + k], calExp[(size_t)bin * CK + k]);
                fprintf(f, "\n");
            }
            fclose(f);
        }
    }
    if (!statsPath.empty()) {
        FILE* f = fopen(statsPath.c_str(), "w");
        fprintf(f, "metric\tvalue\n");
        fprintf(f, "k\t%d\nwindow\t%d\nwindow_span\t%d\nmarkers\t%u\nmarkers_kept\t%u\n", k, W, span, nmk, nG);
        fprintf(f, "markers_zero_support\t%llu\nmarkers_high_copy\t%llu\nmedian_support\t%u\nmedian_gap\t%u\n",
                (unsigned long long)nZero, (unsigned long long)nHigh, medSup, medGap);
        fprintf(f, "mean_read_len\t%.1f\nreads\t%llu\nreads_linked\t%llu\nhits_dropped\t%llu\nhits_isolated\t%llu\n",
                meanRlen, (unsigned long long)tab->nRecs, (unsigned long long)tab->nLinked,
                (unsigned long long)tab->nDrop, (unsigned long long)tab->nIso);
        fprintf(f, "p_site\t%.6f\nq_model\t%.6f\nq_observed\t%.6f\nalpha\t%g\nmax_frac\t%g\n",
                pSite, qModel, qObs, alpha, maxFrac);
        {   // test reads a full window needs when every read has the mean hit rate
            double r = 1.0 - pow(1.0 - pSite, (double)W), qq = r * r / (2.0 * r - r * r);
            int t = 1;
            while (t < 1000000 && binom_lower_tail(t, 0, qq) > alpha) ++t;
            fprintf(f, "t_min_full_window\t%d\n", t);
        }
        fprintf(f, "splits_testable\t%llu\nsplits_with_reads\t%llu\nsplits_callable\t%llu\nuncallable_regions\t%llu\n",
                (unsigned long long)nTest, (unsigned long long)nAnyT, (unsigned long long)nCallable, (unsigned long long)nUncall);
        fprintf(f, "bp_testable\t%llu\nbp_callable\t%llu\ncallable\t%.6f\n",
                (unsigned long long)bpTest, (unsigned long long)bpCallable, bpTest ? (double)bpCallable / (double)bpTest : 0.0);
        fprintf(f, "candidates\t%llu\n", (unsigned long long)nCand);
        fclose(f);
    }
    fprintf(stderr, "[hsk] link done: q_model=%.4f q_observed=%.4f splits=%llu callable=%.4f candidates=%llu\n",
            qModel, qObs, (unsigned long long)nTest, bpTest ? (double)bpCallable / (double)bpTest : 0.0, (unsigned long long)nCand);
    return 0;
}

// ---------- pass 3: partner evidence at candidate splits ----------
// A switch swaps sequence with another haplotype, so the reads that support
// only one side of the junction also carry markers of the partner contig. For
// each candidate split the left-only and right-only reads are counted per
// other contig they hit. A read also counts as anchored on a partner when its
// own hits and its hits on that contig lie in the order of a read that
// crosses a junction; the distance between the last own hit and the first
// partner hit then bounds the junction. A stray hit on another contig is
// easily picked up in a repeat, an anchored read cannot be.

// The bound one anchored read gives of the junction on its own contig: the
// candidate split, and the first and the last base between which the changeover
// of the read lies.
struct JunctionBound { u32 ci, lo, hi; };

struct MixWorkerT {
    std::mutex mtx; std::condition_variable cv; std::deque<std::pair<string, u32>> q; bool stop = false;
    std::thread th;
    vector<u32> loN, roN, loMix, roMix, loAMix, roAMix;   // one-sided reads per other contig, all and anchored
    vector<JunctionBound> outB, inB;   // bounds of the reads that leave this contig (own hits, then partner hits) and of those that enter it
    LinkScratch sc; vector<LinkHit> all;
    vector<u32> rContig, rFirst, rLast; vector<i32> rSA, rSB;
    u64 nRecs = 0, nNear = 0, nDrop = 0, nIso = 0;
};

static void mix_process(MixWorkerT& w, const string& data, u32, const LinkCtx& C,
                        const vector<i32>& candOf, const vector<u8>& near, u32 nContig) {
    vector<LinkHit>& hs = w.sc.hs;
    vector<LinkHit>& kept = w.sc.kept;
    vector<i32>& sts = w.sc.sts;
    vector<u8>& status = w.sc.status;
    vector<LinkHit>& all = w.all;
    size_t p = 0;
    while (p + 12 <= data.size()) {
        u32 rlen = 0, nh = 0;
        memcpy(&rlen, data.data() + p + 4, 4);
        memcpy(&nh, data.data() + p + 8, 4);
        p += 12;
        const u8* hb = (const u8*)data.data() + p;
        p += (size_t)nh * 9;
        ++w.nRecs;
        if (nh == 0) continue;
        bool anyNear = false;
        for (u32 j = 0; j < nh && !anyNear; ++j) {
            u32 mid; memcpy(&mid, hb + j * 9, 4);
            if (mid < C.giOf.size() && C.giOf[mid] != NONE32 && near[C.giOf[mid]]) anyNear = true;
        }
        if (!anyNear || !link_read_hits(hb, nh, rlen, C, w.sc)) continue;
        all.clear(); w.rContig.clear(); w.rFirst.clear(); w.rLast.clear(); w.rSA.clear(); w.rSB.clear();
        size_t i = 0;
        while (i < hs.size()) {
            u32 c = C.gcontig[hs[i].gi];
            size_t j = i;
            while (j < hs.size() && C.gcontig[hs[j].gi] == c) ++j;
            i32 st0 = 0;
            link_kept_hits(hs, i, j, rlen, C, sts, kept, st0, w.nDrop);
            link_drop_isolated(C, kept, w.nIso);
            if (!kept.empty()) {
                i32 sA = 0, sB = -1;
                link_capable_range(C, c, st0, rlen, sA, sB);
                if (sA <= sB) {
                    w.rContig.push_back(c); w.rFirst.push_back((u32)all.size());
                    all.insert(all.end(), kept.begin(), kept.end());
                    w.rLast.push_back((u32)all.size() - 1);
                    w.rSA.push_back(sA); w.rSB.push_back(sB);
                }
            }
            i = j;
        }
        if (w.rContig.empty()) continue;
        ++w.nNear;
        for (size_t r = 0; r < w.rContig.size(); ++r) {
            i32 a0 = 0;
            if (!link_split_status(all.data() + w.rFirst[r], all.data() + w.rLast[r] + 1,
                                   C, w.rSA[r], w.rSB[r], status, a0)) continue;
            for (size_t z = 0; z < status.size(); ++z) {
                i32 ci = candOf[a0 + (i32)z];
                u8 st = status[z];
                if (ci < 0 || st == 0 || st == 3) continue;
                bool left = st == 1;
                if (left) ++w.loN[ci]; else ++w.roN[ci];
                size_t base = (size_t)ci * nContig;
                for (size_t r2 = 0; r2 < w.rContig.size(); ++r2) {
                    if (w.rContig[r2] == w.rContig[r]) continue;
                    if (left) ++w.loMix[base + w.rContig[r2]]; else ++w.roMix[base + w.rContig[r2]];
                }
                // A read that crosses a junction follows this contig up to it
                // and the partner contig from there on, or the other way round:
                // along the read its hits on the two contigs lie one after the
                // other, and the junction lies between the last hit before and
                // the first hit after the changeover. Only such a read is
                // anchored on the partner contig; a stray hit in a repeat lies
                // between the own hits of the read. The order is read off the
                // read itself, because near a junction (the start of a
                // collinear block) the coordinates of two haplotypes need not
                // agree, and the side a read takes at this split says nothing
                // about the direction in which it crossed.
                u32 ownMinF = 0xFFFFFFFFu, ownMaxF = 0;
                size_t ownFirst = 0, ownLast = 0;      // own hit first / last along the read
                for (u32 z2 = w.rFirst[r]; z2 <= w.rLast[r]; ++z2) {
                    if (all[z2].f < ownMinF) { ownMinF = all[z2].f; ownFirst = z2; }
                    if (all[z2].f > ownMaxF) { ownMaxF = all[z2].f; ownLast = z2; }
                }
                const i32 sSplit = a0 + (i32)z;
                const i64 sBack = (i64)C.gpos[sSplit] - (i64)C.span;
                const i64 sTo = (i64)C.gpos[sSplit + 1] + (i64)C.k + (i64)C.span;
                for (size_t r2 = 0; r2 < w.rContig.size(); ++r2) {
                    if (w.rContig[r2] == w.rContig[r]) continue;
                    u32 oMinF = 0xFFFFFFFFu, oMaxF = 0;
                    for (u32 z2 = w.rFirst[r2]; z2 <= w.rLast[r2]; ++z2) {
                        if (all[z2].f < oMinF) oMinF = all[z2].f;
                        if (all[z2].f > oMaxF) oMaxF = all[z2].f;
                    }
                    i64 x, d, lo, hi;
                    bool leaving;
                    if ((i64)oMinF >= (i64)ownMaxF + (i64)C.k) {          // this contig, then the partner
                        x = (i64)C.gpos[all[ownLast].gi]; d = (i64)oMinF - (i64)ownMaxF;
                        lo = x + (i64)C.k; hi = x + d; leaving = true;
                    } else if ((i64)ownMinF >= (i64)oMaxF + (i64)C.k) {   // the partner, then this contig
                        x = (i64)C.gpos[all[ownFirst].gi]; d = (i64)ownMinF - (i64)oMaxF;
                        lo = x - d; hi = x; leaving = false;
                    } else {
                        continue;                                       // hits interleaved: no changeover
                    }
                    // the changeover must lie where the read lost its bridge
                    if (hi < sBack || lo > sTo) continue;
                    if (lo < 0) lo = 0;
                    (leaving ? w.outB : w.inB).push_back({(u32)ci, (u32)lo, (u32)hi});
                    if (left) ++w.loAMix[base + w.rContig[r2]]; else ++w.roAMix[base + w.rContig[r2]];
                }
            }
        }
    }
}

static int cmd_linkmix(int argc, char** argv){
    string keptPath, candPath, evPath, outPath;
    int k = 21, W = 1, span = 0, threads = 4, isoDist = 5000;
    double tolAbs = 20.0, tolFrac = 0.075, capAbs = 0.0, capFrac = 0.0;
    for (int i = 2; i < argc; ++i) {
        string a = argv[i];
        auto nxt = [&]() -> string { if (i + 1 >= argc) { fprintf(stderr, "[hsk] missing value for %s\n", a.c_str()); exit(2);} return string(argv[++i]); };
        if (a == "--kept") keptPath = nxt();
        else if (a == "--cand") candPath = nxt();
        else if (a == "--evidence") evPath = nxt();
        else if (a == "--k") k = stoi(nxt());
        else if (a == "--window") W = stoi(nxt());
        else if (a == "--window-span") span = stoi(nxt());
        else if (a == "--tol-abs") tolAbs = stod(nxt());
        else if (a == "--tol-frac") tolFrac = stod(nxt());
        else if (a == "--cap-abs") capAbs = stod(nxt());
        else if (a == "--cap-frac") capFrac = stod(nxt());
        else if (a == "--iso-dist") isoDist = stoi(nxt());
        else if (a == "--out") outPath = nxt();
        else if (a == "--threads") threads = stoi(nxt());
        else { fprintf(stderr, "[hsk] unknown arg %s\n", a.c_str()); return 2; }
    }
    if (keptPath.empty() || candPath.empty() || evPath.empty() || outPath.empty()) { usage(); return 2; }
    if (W < 1) W = 1;
    if (span < 0) span = 0;
    LinkCtx C; C.k = k; C.W = W; C.span = span;
    C.tolAbs = tolAbs; C.tolFrac = tolFrac; C.capAbs = capAbs; C.capFrac = capFrac; C.iso = isoDist;
    {
        gzFile kg = gzopen(keptPath.c_str(), "rb");
        if (!kg) { fprintf(stderr, "[hsk] cannot open %s\n", keptPath.c_str()); return 1; }
        char line[4096]; bool first = true;
        while (gzgets(kg, line, sizeof(line))) {
            char* fld[8]; int nf = split_fields(line, fld, 8);
            if (first) { first = false; continue; }
            if (nf < 5 || fld[0][0] < '0' || fld[0][0] > '9') continue;
            u32 gi = (u32)strtoul(fld[4], nullptr, 10);
            if (gi != C.nG()) { fprintf(stderr, "[hsk] kept marker table is not in gi order\n"); gzclose(kg); return 1; }
            u32 mid = (u32)strtoul(fld[0], nullptr, 10);
            if (mid >= C.giOf.size()) C.giOf.resize((size_t)mid + 1, NONE32);
            C.giOf[mid] = gi;
            if (C.cname.empty() || fld[1] != C.cname.back()) { C.cname.push_back(fld[1]); C.cstart.push_back(gi); }
            C.gpos.push_back((u32)strtoul(fld[2], nullptr, 10));
            C.gcontig.push_back((u32)C.cname.size() - 1);
        }
        gzclose(kg);
    }
    if (C.nG() < 3) { fprintf(stderr, "[hsk] too few kept markers\n"); return 1; }
    C.cend.assign(C.nContigs(), 0);
    for (u32 g = 0; g < C.nG(); ++g) C.cend[C.gcontig[g]] = g;
    link_build_windows(C);

    // candidates: header + rows, split index is the first column
    string header;
    vector<string> lines;
    vector<u32> candS;
    {
        gzFile f = gzopen(candPath.c_str(), "rb");
        if (!f) { fprintf(stderr, "[hsk] cannot open %s\n", candPath.c_str()); return 1; }
        char line[4096]; bool first = true;
        while (gzgets(f, line, sizeof(line))) {
            string s(line);
            while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
            if (first) { first = false; header = s; continue; }
            if (s.empty() || s[0] < '0' || s[0] > '9') continue;
            candS.push_back((u32)strtoul(s.c_str(), nullptr, 10));
            lines.push_back(s);
        }
        gzclose(f);
    }
    FILE* out = fopen(outPath.c_str(), "w");
    if (!out) { fprintf(stderr, "[hsk] cannot write %s\n", outPath.c_str()); return 1; }
    fprintf(out, "%s\tlo_total\tro_total\tpartner\tlo_mix\tro_mix\tpartner2\tlo_mix2\tro_mix2\tn_partners\tanchor_lo\tanchor_hi\tanchor_n\tlo_anchor\tro_anchor\town_lo\town_hi\town_n\tpar_lo\tpar_hi\tpar_n\n", header.c_str());
    const u32 nG = C.nG(), nContig = C.nContigs(), nCand = (u32)candS.size();
    fprintf(stderr, "[hsk] linkmix: candidates=%u contigs=%u window=%d span=%d\n", nCand, nContig, W, span);
    if (nCand == 0) { fclose(out); return 0; }
    vector<i32> candOf(nG, -1); vector<u8> near(nG, 0);
    for (u32 i = 0; i < nCand; ++i) {
        u64 s = candS[i];
        if (s + 1 >= nG || C.gcontig[s] != C.gcontig[s + 1]) continue;
        candOf[s] = (i32)i;
        for (u64 g = C.lw[s]; g <= C.rw[s]; ++g) near[g] = 1;
    }
    // the per-worker tables grow with candidates x contigs; cap the threads
    double perWorker = (double)nCand * (double)nContig * 16.0 + (double)nG * 10.0;
    int maxThreads = (int)max(1.0, 8e9 / max(1.0, perWorker));
    if (threads > maxThreads) threads = maxThreads;
    if (threads < 1) threads = 1;
    vector<u32> loN(nCand, 0), roN(nCand, 0), loMix, roMix, loAMix, roAMix;
    vector<JunctionBound> outB, inB;
    {
        FILE* ev = open_evidence(evPath, k);
        if (!ev) { fclose(out); return 1; }
        vector<std::unique_ptr<MixWorkerT>> ws(threads);
        for (auto& w : ws) {
            w = std::make_unique<MixWorkerT>();
            w->loN.assign(nCand, 0); w->roN.assign(nCand, 0);
            w->loMix.assign((size_t)nCand * nContig, 0); w->roMix.assign((size_t)nCand * nContig, 0);
            w->loAMix.assign((size_t)nCand * nContig, 0); w->roAMix.assign((size_t)nCand * nContig, 0);
        }
        evidence_map(ev, ws, [&](MixWorkerT& w, const string& d, u32 n) { mix_process(w, d, n, C, candOf, near, nContig); });
        fclose(ev);
        loMix.assign((size_t)nCand * nContig, 0); roMix.assign((size_t)nCand * nContig, 0);
        loAMix.assign((size_t)nCand * nContig, 0); roAMix.assign((size_t)nCand * nContig, 0);
        for (auto& w : ws) {
            for (u32 i = 0; i < nCand; ++i) { loN[i] += w->loN[i]; roN[i] += w->roN[i]; }
            for (size_t z = 0; z < loMix.size(); ++z) {
                loMix[z] += w->loMix[z]; roMix[z] += w->roMix[z];
                loAMix[z] += w->loAMix[z]; roAMix[z] += w->roAMix[z];
            }
            outB.insert(outB.end(), w->outB.begin(), w->outB.end());
            inB.insert(inB.end(), w->inB.begin(), w->inB.end());
        }
    }
    // median bounds per candidate: of every anchored read, and of each direction of the changeover apart
    struct Bounds { u32 lo, hi, n; };
    vector<Bounds> everyB(nCand, {0, 0, 0}), ownB(nCand, {0, 0, 0}), parB(nCand, {0, 0, 0});
    auto medians = [&](vector<JunctionBound>& v, vector<Bounds>& b) {
        sort(v.begin(), v.end(), [](const JunctionBound& a, const JunctionBound& c) { return a.ci < c.ci; });
        vector<u32> los, his;
        size_t z = 0;
        while (z < v.size()) {
            u32 ci = v[z].ci;
            los.clear(); his.clear();
            while (z < v.size() && v[z].ci == ci) { los.push_back(v[z].lo); his.push_back(v[z].hi); ++z; }
            if (ci >= nCand) continue;
            nth_element(los.begin(), los.begin() + los.size() / 2, los.end());
            nth_element(his.begin(), his.begin() + his.size() / 2, his.end());
            b[ci] = {los[los.size() / 2], his[his.size() / 2], (u32)los.size()};
        }
    };
    vector<JunctionBound> every(outB);
    every.insert(every.end(), inB.begin(), inB.end());
    medians(every, everyB); medians(outB, ownB); medians(inB, parB);
    for (u32 i = 0; i < nCand; ++i) {
        // the partner is the contig the most one-sided reads are anchored on; without anchored reads it is
        // the contig with the most one-sided reads, and the event rules see no partner evidence in it
        u32 best = NONE32, best2 = NONE32, nPart = 0, anchored = 0;
        for (u32 c = 0; c < nContig; ++c) {
            u32 tot = loMix[(size_t)i * nContig + c] + roMix[(size_t)i * nContig + c];
            if (!tot) continue;
            ++nPart;
            u32 anc = loAMix[(size_t)i * nContig + c] + roAMix[(size_t)i * nContig + c];
            if (best == NONE32 || anc > anchored || (anc == anchored &&
                tot > loMix[(size_t)i * nContig + best] + roMix[(size_t)i * nContig + best])) {
                best2 = best; best = c; anchored = anc;
            } else if (best2 == NONE32 || tot > loMix[(size_t)i * nContig + best2] + roMix[(size_t)i * nContig + best2]) best2 = c;
        }
        fprintf(out, "%s\t%u\t%u\t%s\t%u\t%u\t%s\t%u\t%u\t%u\t%u\t%u\t%u\t%u\t%u\t%u\t%u\t%u\t%u\t%u\t%u\n", lines[i].c_str(), loN[i], roN[i],
                best == NONE32 ? "-" : C.cname[best].c_str(),
                best == NONE32 ? 0 : loMix[(size_t)i * nContig + best],
                best == NONE32 ? 0 : roMix[(size_t)i * nContig + best],
                best2 == NONE32 ? "-" : C.cname[best2].c_str(),
                best2 == NONE32 ? 0 : loMix[(size_t)i * nContig + best2],
                best2 == NONE32 ? 0 : roMix[(size_t)i * nContig + best2], nPart,
                everyB[i].n ? everyB[i].lo : 0, everyB[i].n ? everyB[i].hi : 0, everyB[i].n,
                best == NONE32 ? 0 : loAMix[(size_t)i * nContig + best],
                best == NONE32 ? 0 : roAMix[(size_t)i * nContig + best],
                ownB[i].n ? ownB[i].lo : 0, ownB[i].n ? ownB[i].hi : 0, ownB[i].n,
                parB[i].n ? parB[i].lo : 0, parB[i].n ? parB[i].hi : 0, parB[i].n);
    }
    fclose(out);
    fprintf(stderr, "[hsk] linkmix done\n");
    return 0;
}


int main(int argc, char** argv){
    if (argc < 2) { usage(); return 2; }
    string sub = argv[1];
    if (sub == "scan") return cmd_scan(argc, argv);
    if (sub == "hapkmers") return cmd_hapkmers(argc, argv);
    if (sub == "link") return cmd_link(argc, argv);
    if (sub == "linkmix") return cmd_linkmix(argc, argv);
    usage();
    return 2;
}
