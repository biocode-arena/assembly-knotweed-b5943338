// De novo de Bruijn graph assembler (original implementation).
// Counts canonical k-mers, builds a directed de Bruijn graph from solid
// k-mers, prunes tips and bubbles, and emits maximal non-branching unitigs.
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

static const char* BASES = "ACGT";
static inline int base_code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
static inline uint64_t revcomp_kmer(uint64_t code, int k) {
    uint64_t out = 0;
    for (int i = 0; i < k; ++i) {
        out = (out << 2) | (uint64_t)((code & 3ULL) ^ 3ULL);
        code >>= 2;
    }
    return out;
}

// ---------------- gzip / inflate (DEFLATE) ----------------
// Minimal streaming inflate sufficient for gzip files produced by standard tools.
struct Huffman {
    int counts[16] = {0};
    std::vector<int> symbols; // sorted by (length, symbol)
    bool build(const std::vector<int>& lengths) {
        std::memset(counts, 0, sizeof(counts));
        int n = (int)lengths.size();
        for (int l : lengths) if (l > 0) {
            if (l > 15) return false;
            counts[l]++;
        }
        counts[0] = 0;
        int offs[16] = {0};
        for (int i = 1; i < 16; ++i) offs[i] = offs[i-1] + counts[i-1];
        symbols.assign(n, -1);
        // place symbols in order of length then symbol value
        std::vector<int> pos(16);
        for (int i = 0; i < 16; ++i) pos[i] = offs[i];
        for (int sym = 0; sym < n; ++sym) {
            int l = lengths[sym];
            if (l) symbols[pos[l]++] = sym;
        }
        // symbols now grouped by length, but within length they are in symbol order
        // because we iterated sym ascending. Good.
        return true;
    }
};

template <typename BR>
static int huff_decode(BR& br, const Huffman& h) {
    int code = 0, first = 0, index = 0;
    for (int len = 1; len <= 15; ++len) {
        int b = br.get_bit();
        if (b < 0) return -1;
        code |= b;
        int cnt = h.counts[len];
        if (code - first < cnt) {
            return h.symbols[index + (code - first)];
        }
        index += cnt;
        first = (first + cnt) << 1;
        code <<= 1;
    }
    return -1;
}

static const int LEN_BASE[29] = {3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258};
static const int LEN_EXTRA[29] = {0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0};
static const int DIST_BASE[32] = {1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577,32769,65537};
static const int DIST_EXTRA[32] = {0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13,13,13};

// Whole-file inflate: read entire .gz, decompress, serve bytes from memory.
// Acceptable for development-scale inputs; plain files are streamed separately.
struct GzipWhole {
    std::string data;
    size_t pos = 0;
    bool ok = false;
    explicit GzipWhole(const std::string& path) {
        std::ifstream f(path, std::ios::binary);
        if (!f) return;
        f.seekg(0, std::ios::end);
        std::streampos sz = f.tellg();
        if (sz < 0) return;
        f.seekg(0, std::ios::beg);
        std::vector<unsigned char> comp((size_t)sz);
        if (sz > 0) f.read(reinterpret_cast<char*>(comp.data()), sz);
        if (comp.size() < 18) return;
        if (!(comp[0]==0x1f && comp[1]==0x8b && comp[2]==8)) return;
        unsigned char flg = comp[3];
        size_t p = 10;
        if (flg & 4) { // FEXTRA
            if (p+2 > comp.size()) return;
            int xlen = comp[p] | (comp[p+1]<<8); p += 2 + xlen;
        }
        if (flg & 8) { while (p < comp.size() && comp[p] != 0) ++p; ++p; } // FNAME
        if (flg & 16) { while (p < comp.size() && comp[p] != 0) ++p; ++p; } // FCOMMENT
        if (flg & 2) p += 2; // FHCRC
        if (p >= comp.size()) return;
        // Inflate from comp[p..]
        std::vector<unsigned char> out;
        out.reserve(comp.size()*3);
        // Memory bit reader
        struct MemBR {
            const unsigned char* d; size_t n; size_t pos=0;
            uint32_t bitbuf=0; int bitcnt=0;
            int get_bit() {
                if (bitcnt==0) {
                    if (pos>=n) return -1;
                    bitbuf = d[pos++]; bitcnt=8;
                }
                int b = bitbuf & 1; bitbuf >>= 1; --bitcnt; return b;
            }
            int get_bits(int k) { int v=0; for(int i=0;i<k;++i){int b=get_bit(); if(b<0) return -1; v|=(b<<i);} return v; }
            void align() { bitcnt=0; bitbuf=0; }
        };
        MemBR mbr{comp.data()+p, comp.size()-p};
        bool last = false;
        while (!last) {
            int bfinal = mbr.get_bit(); if (bfinal<0) return;
            int btype = mbr.get_bits(2); if (btype<0) return;
            last = (bfinal==1);
            if (btype==0) {
                mbr.align();
                // byte aligned: need to read LEN/NLEN from raw bytes. Our bit reader
                // consumed bits; pos points to next byte after alignment because
                // bitcnt was reset but we may have consumed a partial byte.
                // Track: when bitcnt>0, the current byte was already consumed into bitbuf.
                // align() discards remaining bits of that byte, and pos is next byte. Good.
                if (mbr.pos+4 > mbr.n) return;
                int len = mbr.d[mbr.pos] | (mbr.d[mbr.pos+1]<<8); mbr.pos+=2;
                int nlen = mbr.d[mbr.pos] | (mbr.d[mbr.pos+1]<<8); mbr.pos+=2;
                if ((len ^ nlen) != 0xFFFF) return;
                if (mbr.pos+len > mbr.n) return;
                out.insert(out.end(), mbr.d+mbr.pos, mbr.d+mbr.pos+len);
                mbr.pos += len;
            } else if (btype==1 || btype==2) {
                Huffman lit, dist;
                if (btype==1) {
                    std::vector<int> ll(288,0), dd(32,0);
                    for (int i=0;i<144;++i) ll[i]=8;
                    for (int i=144;i<256;++i) ll[i]=9;
                    for (int i=256;i<280;++i) ll[i]=7;
                    for (int i=280;i<288;++i) ll[i]=8;
                    for (int i=0;i<32;++i) dd[i]=5;
                    lit.build(ll); dist.build(dd);
                } else {
                    int hlit = mbr.get_bits(5)+257;
                    int hdist = mbr.get_bits(5)+1;
                    int hclen = mbr.get_bits(4)+4;
                    if (hlit>288 || hdist>32) return;
                    static const int ORDER[19] = {16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15};
                    std::vector<int> cl(19,0);
                    for (int i=0;i<hclen;++i) cl[ORDER[i]] = mbr.get_bits(3);
                    Huffman ch; if (!ch.build(cl)) return;
                    std::vector<int> lens;
                    lens.reserve(hlit+hdist);
                    while ((int)lens.size() < hlit+hdist) {
                        int sym = huff_decode(mbr, ch);
                        if (sym<0) return;
                        if (sym<16) lens.push_back(sym);
                        else if (sym==16) {
                            if (lens.empty()) return;
                            int rep = 3 + mbr.get_bits(2);
                            int prev = lens.back();
                            for (int i=0;i<rep;++i) lens.push_back(prev);
                        } else if (sym==17) {
                            int rep = 3 + mbr.get_bits(3);
                            for (int i=0;i<rep;++i) lens.push_back(0);
                        } else if (sym==18) {
                            int rep = 11 + mbr.get_bits(7);
                            for (int i=0;i<rep;++i) lens.push_back(0);
                        }
                    }
                    if ((int)lens.size() > hlit+hdist) return;
                    std::vector<int> ll(lens.begin(), lens.begin()+hlit);
                    std::vector<int> dd(lens.begin()+hlit, lens.end());
                    if (!lit.build(ll) || !dist.build(dd)) return;
                }
                while (true) {
                    int sym = huff_decode(mbr, lit);
                    if (sym<0) return;
                    if (sym==256) break;
                    if (sym<256) { out.push_back((unsigned char)sym); }
                    else {
                        int li = sym-257;
                        if (li>=29) return;
                        int length = LEN_BASE[li] + mbr.get_bits(LEN_EXTRA[li]);
                        int dsym = huff_decode(mbr, dist);
                        if (dsym<0 || dsym>=32) return;
                        int distance = DIST_BASE[dsym] + mbr.get_bits(DIST_EXTRA[dsym]);
                        if (distance > (int)out.size()) return;
                        size_t start = out.size() - distance;
                        for (int i=0;i<length;++i) out.push_back(out[start+i]);
                    }
                }
            } else {
                return;
            }
        }
        data.assign(reinterpret_cast<char*>(out.data()), out.size());
        ok = true;
    }
    bool getline(std::string& line) {
        if (pos >= data.size()) return false;
        size_t nl = data.find('\n', pos);
        if (nl == std::string::npos) {
            line = data.substr(pos);
            pos = data.size();
        } else {
            line = data.substr(pos, nl-pos);
            pos = nl+1;
        }
        if (!line.empty() && line.back()=='\r') line.pop_back();
        return true;
    }
};

// ---------------- k-mer counting ----------------
struct KmerTable {
    std::vector<uint64_t> keys;
    std::vector<uint32_t> counts;
    size_t mask = 0;
    size_t used = 0;
    KmerTable() { init(1<<22); }
    void init(size_t pow2) {
        keys.assign(pow2, UINT64_MAX);
        counts.assign(pow2, 0);
        mask = pow2-1;
        used = 0;
    }
    void grow() {
        std::vector<uint64_t> oldk = std::move(keys);
        std::vector<uint32_t> oldc = std::move(counts);
        size_t newsize = (mask+1)*2;
        keys.assign(newsize, UINT64_MAX);
        counts.assign(newsize, 0);
        mask = newsize-1;
        used = 0;
        for (size_t i=0;i<oldk.size();++i) if (oldk[i]!=UINT64_MAX) {
            size_t idx = splitmix64(oldk[i]) & mask;
            while (keys[idx]!=UINT64_MAX) idx = (idx+1)&mask;
            keys[idx]=oldk[i]; counts[idx]=oldc[i]; ++used;
        }
    }
    inline void add(uint64_t key) {
        if ((used+1)*10 > (mask+1)*7) grow();
        size_t idx = splitmix64(key) & mask;
        while (true) {
            uint64_t cur = keys[idx];
            if (cur==UINT64_MAX) { keys[idx]=key; counts[idx]=1; ++used; return; }
            if (cur==key) { ++counts[idx]; return; }
            idx = (idx+1)&mask;
        }
    }
};

// ---------------- graph ----------------
struct Graph {
    int k = 0;
    uint64_t mask_km1 = 0; // for k-1
    std::vector<uint64_t> nodes; // sorted (k-1)-mers
    std::vector<uint32_t> out_start; // size nodes+1
    std::vector<uint32_t> indegree;
    std::vector<uint64_t> edge_key; // sorted by prefix
    std::vector<uint32_t> edge_count;
    std::vector<uint32_t> edge_src;
    std::vector<uint32_t> edge_dst;
    std::vector<uint8_t> edge_base; // last base
    size_t num_edges() const { return edge_key.size(); }
    int outdegree(uint32_t v) const { return (int)(out_start[v+1]-out_start[v]); }
};

static Graph build_graph(const std::vector<std::pair<uint64_t,uint32_t>>& edges_sorted, int k) {
    Graph g; g.k=k;
    g.mask_km1 = (k-1>=32) ? 0xFFFFFFFFULL : ((1ULL << (2*(k-1))) - 1ULL);
    size_t E = edges_sorted.size();
    g.edge_key.resize(E); g.edge_count.resize(E);
    for (size_t i=0;i<E;++i){ g.edge_key[i]=edges_sorted[i].first; g.edge_count[i]=edges_sorted[i].second; }
    // nodes
    std::vector<uint64_t> all; all.reserve(2*E);
    for (auto &e: edges_sorted) { all.push_back(e.first>>2); all.push_back(e.first & g.mask_km1); }
    std::sort(all.begin(), all.end());
    all.erase(std::unique(all.begin(), all.end()), all.end());
    g.nodes = std::move(all);
    g.out_start.assign(g.nodes.size()+1, 0);
    g.edge_src.resize(E); g.edge_dst.resize(E); g.edge_base.resize(E);
    // out_start by scanning sorted edges (prefix order)
    size_t node_ptr = 0;
    // We need out_start for each node in order; iterate edges grouped
    size_t i=0;
    // First set all out_start via pointer walk
    // Use two pointers: for each node, count edges with that prefix
    size_t eidx=0;
    for (size_t ni=0; ni<g.nodes.size(); ++ni) {
        g.out_start[ni] = (uint32_t)eidx;
        while (eidx<E && (g.edge_key[eidx]>>2)==g.nodes[ni]) {
            g.edge_src[eidx]=(uint32_t)ni;
            g.edge_base[eidx]=(uint8_t)(g.edge_key[eidx]&3ULL);
            ++eidx;
        }
    }
    g.out_start[g.nodes.size()] = (uint32_t)eidx;
    // indegree and dst via suffix-sorted copy
    std::vector<std::pair<uint64_t,uint32_t>> by_suffix;
    by_suffix.reserve(E);
    for (size_t ei=0; ei<E; ++ei) by_suffix.emplace_back(g.edge_key[ei] & g.mask_km1, (uint32_t)ei);
    std::sort(by_suffix.begin(), by_suffix.end());
    g.indegree.assign(g.nodes.size(), 0);
    size_t sidx=0;
    for (size_t ni=0; ni<g.nodes.size(); ++ni) {
        uint32_t cnt=0;
        while (sidx<by_suffix.size() && by_suffix[sidx].first==g.nodes[ni]) {
            g.edge_dst[by_suffix[sidx].second]=(uint32_t)ni;
            ++cnt; ++sidx;
        }
        g.indegree[ni]=cnt;
    }
    return g;
}

static std::vector<std::pair<uint64_t,uint32_t>> filter_edges(const Graph& g, const std::vector<char>& keep) {
    std::vector<std::pair<uint64_t,uint32_t>> out;
    out.reserve(g.num_edges());
    for (size_t i=0;i<g.num_edges();++i) if (keep[i]) out.emplace_back(g.edge_key[i], g.edge_count[i]);
    return out;
}

// Find tip edges: dead-end unique paths.
static std::vector<char> find_tip_edges(const Graph& g, int max_len) {
    std::vector<char> remove(g.num_edges(), 0);
    std::vector<char> in_path(g.nodes.size(), 0);
    // Forward from indegree==0 nodes
    for (size_t start=0; start<g.nodes.size(); ++start) {
        if (g.indegree[start]!=0) continue;
        if (g.outdegree((uint32_t)start)==0) continue;
        // follow unique path
        std::vector<uint32_t> path;
        uint32_t cur=(uint32_t)start;
        bool dead=false;
        while (true) {
            if (g.outdegree(cur)!=1) { dead = (g.outdegree(cur)==0); break; }
            uint32_t ei = g.out_start[cur];
            path.push_back(ei);
            cur = g.edge_dst[ei];
            if ((int)path.size()>max_len) { dead=false; break; }
            if (in_path[cur]) { dead=false; break; }
            in_path[cur]=1;
            if (g.outdegree(cur)==0) { dead=true; break; }
            if (g.outdegree(cur)!=1) { dead=false; break; }
            // continue if next node indegree==1 (unique), else stop (branching merge)
            if (g.indegree[cur]!=1) { dead=false; break; }
        }
        for (uint32_t v: path) {} // clear marks below
        // clear in_path marks for visited nodes (we marked targets)
        // Re-walk to clear: simpler reset all marked by scanning path targets
        for (uint32_t ei: path) in_path[g.edge_dst[ei]]=0;
        if (dead && !path.empty() && (int)path.size()<=max_len) {
            for (uint32_t ei: path) remove[ei]=1;
        }
    }
    // Backward from outdegree==0 nodes
    for (size_t end=0; end<g.nodes.size(); ++end) {
        if (g.outdegree((uint32_t)end)!=0) continue;
        if (g.indegree[end]==0) continue;
        std::vector<uint32_t> path;
        uint32_t cur=(uint32_t)end;
        bool dead=false;
        while (true) {
            if (g.indegree[cur]!=1) { dead = (g.indegree[cur]==0); break; }
            // find sole incoming edge
            uint32_t found = UINT32_MAX;
            // scan all edges? Need reverse index. Instead scan out edges of predecessors is expensive.
            // We use a helper: iterate over all edges of nodes? Not available.
            // Break: backward tip detection via forward pass already covers most tips
            // (tips starting at indegree 0). Tips starting at branching node with
            // indegree>0 are handled by forward pass only if start indegree==0.
            // To handle branching-start tips, we do a different approach below.
            (void)found;
            break;
        }
        (void)path; (void)dead;
    }
    // Branching-start tips: for each node with outdegree>=2, try each outgoing edge
    // as start of a unique path ending in dead end.
    for (size_t start=0; start<g.nodes.size(); ++start) {
        if (g.outdegree((uint32_t)start)<2) continue;
        for (uint32_t ei0=g.out_start[start]; ei0<g.out_start[start+1]; ++ei0) {
            std::vector<uint32_t> path; path.push_back(ei0);
            uint32_t cur = g.edge_dst[ei0];
            bool dead=false;
            if (g.outdegree(cur)==0) dead=true;
            while (!dead && g.outdegree(cur)==1 && g.indegree[cur]==1) {
                uint32_t ei = g.out_start[cur];
                path.push_back(ei);
                cur = g.edge_dst[ei];
                if ((int)path.size()>max_len) break;
                if (g.outdegree(cur)==0) { dead=true; break; }
            }
            if (dead && (int)path.size()<=max_len) {
                for (uint32_t ei: path) remove[ei]=1;
            }
        }
    }
    return remove;
}

// Bubble detection: two unique paths between same endpoints.
static std::vector<char> find_bubble_edges(const Graph& g, int max_len) {
    std::vector<char> remove(g.num_edges(), 0);
    std::vector<char> node_done(g.nodes.size(), 0);
    for (size_t start=0; start<g.nodes.size(); ++start) {
        if (node_done[start]) continue;
        if (g.outdegree((uint32_t)start)!=2) continue;
        if (g.indegree[start]!=1) continue;
        // explore both outgoing edges
        std::vector<std::vector<uint32_t>> paths;
        std::vector<uint32_t> ends;
        bool ok=true;
        for (uint32_t ei0=g.out_start[start]; ei0<g.out_start[start+1]; ++ei0) {
            std::vector<uint32_t> path; path.push_back(ei0);
            uint32_t cur = g.edge_dst[ei0];
            while (g.outdegree(cur)==1 && g.indegree[cur]==1) {
                uint32_t ei = g.out_start[cur];
                path.push_back(ei);
                cur = g.edge_dst[ei];
                if ((int)path.size()>max_len) { ok=false; break; }
            }
            if (!ok) break;
            if (g.indegree[cur]!=2) { ok=false; break; } // must reconverge at branching node
            paths.push_back(std::move(path));
            ends.push_back(cur);
        }
        if (!ok || paths.size()!=2 || ends[0]!=ends[1]) continue;
        // choose higher total count; tie -> first path (smaller base, deterministic)
        uint64_t c0=0,c1=0;
        for (uint32_t ei: paths[0]) c0+=g.edge_count[ei];
        for (uint32_t ei: paths[1]) c1+=g.edge_count[ei];
        const auto& loser = (c0>=c1 ? paths[1] : paths[0]);
        for (uint32_t ei: loser) remove[ei]=1;
        node_done[start]=1;
        // mark internal nodes done to avoid reprocessing inside bubble
        for (auto &p: paths) for (uint32_t ei: p) node_done[g.edge_dst[ei]]=1;
    }
    return remove;
}

static std::string decode_kmer(uint64_t code, int k) {
    std::string s(k,'A');
    for (int i=k-1;i>=0;--i){ s[i]=BASES[code&3ULL]; code>>=2; }
    return s;
}
static std::string revcomp_str(const std::string& s) {
    std::string r(s.size(),'A');
    for (size_t i=0;i<s.size();++i) r[s.size()-1-i]=BASES[3-base_code(s[i])];
    return r;
}

int main(int argc, char** argv) {
    if (argc<4) { std::cerr<<"usage: assembler <manifest.tsv> <out.fa> <threads>\n"; return 2; }
    std::string manifest_path = argv[1];
    std::string out_path = argv[2];
    // threads ignored (single-threaded deterministic counting); accepted for interface.
    (void)argv[3];
    // parse manifest
    std::ifstream mf(manifest_path);
    if (!mf) { std::cerr<<"cannot open manifest\n"; return 1; }
    std::string line;
    if (!std::getline(mf,line)) return 1;
    struct Row{ std::string tech; std::vector<std::string> files; };
    std::vector<Row> rows;
    std::string manifest_dir;
    {
        size_t slash = manifest_path.find_last_of('/');
        if (slash!=std::string::npos) manifest_dir = manifest_path.substr(0,slash+1);
    }
    while (std::getline(mf,line)) {
        if (!line.empty() && line.back()=='\r') line.pop_back();
        if (line.empty()) continue;
        std::vector<std::string> fields;
        size_t p=0;
        while (true) {
            size_t t=line.find('\t',p);
            if (t==std::string::npos){ fields.push_back(line.substr(p)); break; }
            fields.push_back(line.substr(p,t-p)); p=t+1;
        }
        if (fields.size()<3) continue;
        Row r; r.tech=fields[1];
        for (char &c: r.tech) c=std::tolower((unsigned char)c);
        size_t q=0;
        while (q<fields[2].size()) {
            size_t comma=fields[2].find(',',q);
            std::string f = (comma==std::string::npos? fields[2].substr(q): fields[2].substr(q,comma-q));
            // trim
            size_t a=f.find_first_not_of(" \t\r"); if(a==std::string::npos){ q=(comma==std::string::npos?fields[2].size():comma+1); continue; }
            size_t b=f.find_last_not_of(" \t\r"); f=f.substr(a,b-a+1);
            if (!f.empty() && f[0]!='/' && !manifest_dir.empty()) f = manifest_dir+f;
            r.files.push_back(f);
            if (comma==std::string::npos) break; q=comma+1;
        }
        rows.push_back(std::move(r));
    }
    if (rows.empty()) { std::ofstream o(out_path); return 0; }
    bool has_ont=false, has_hifi=false, has_ill=false;
    for (auto &r: rows){ if(r.tech=="ont") has_ont=true; else if(r.tech=="hifi") has_hifi=true; else if(r.tech=="illumina") has_ill=true; }
    // peek read length from first file
    int median_len=151;
    {
        // open first file (plain or gz) and read first 20 seq lines
        std::string first = rows[0].files[0];
        std::vector<int> lens;
        if (first.size()>=3 && first.substr(first.size()-3)==".gz") {
            GzipWhole gz(first);
            if (gz.ok) { std::string l; int cnt=0; while(cnt<20 && gz.getline(l)){ if(cnt%4==1) lens.push_back((int)l.size()); ++cnt; } }
        } else {
            std::ifstream f(first); std::string l; int cnt=0; while(cnt<20 && std::getline(f,l)){ if(cnt%4==1) lens.push_back((int)l.size()); ++cnt; }
        }
        if (!lens.empty()){ std::sort(lens.begin(),lens.end()); median_len=lens[lens.size()/2]; }
    }
    int k;
    if (has_ont) k=21;
    else if (has_ill && median_len>=80) k=25;
    else if (has_ill && median_len>=50) k=21;
    else if (has_ill) k=15;
    else k=31; // hifi only
    if (k>31) k=31;
    std::cerr<<"[assembler] tech illumina="<<has_ill<<" ont="<<has_ont<<" hifi="<<has_hifi<<" median_len="<<median_len<<" k="<<k<<"\n";
    uint64_t mask = (k>=32?~0ULL: ((1ULL<<(2*k))-1ULL));
    KmerTable table;
    uint64_t total_bases=0; uint64_t total_reads=0;
    // count
    for (auto &r: rows) {
        for (auto &path: r.files) {
            bool is_gz = path.size()>=3 && path.substr(path.size()-3)==".gz";
            if (is_gz) {
                GzipWhole gz(path);
                if (!gz.ok) { std::cerr<<"failed to decompress "<<path<<"\n"; return 1; }
                std::string l; uint64_t rec=0;
                while (gz.getline(l)) {
                    if (rec%4==1) {
                        ++total_reads; total_bases+=l.size();
                        uint64_t fwd=0, rc=0; int run=0;
                        for (char ch: l) {
                            int code=base_code(ch);
                            if (code<0) { run=0; fwd=0; rc=0; continue; }
                            fwd = ((fwd<<2)| (uint64_t)code) & mask;
                            rc = (rc>>2) | ((uint64_t)(3-code) << (2*(k-1)));
                            ++run;
                            if (run>=k) table.add(std::min(fwd,rc));
                        }
                    }
                    ++rec;
                }
            } else {
                std::ifstream f(path);
                if (!f) { std::cerr<<"cannot open "<<path<<"\n"; return 1; }
                std::string l; uint64_t rec=0;
                while (std::getline(f,l)) {
                    if (rec%4==1) {
                        ++total_reads; total_bases+=l.size();
                        uint64_t fwd=0, rc=0; int run=0;
                        for (char ch: l) {
                            int code=base_code(ch);
                            if (code<0) { run=0; fwd=0; rc=0; continue; }
                            fwd = ((fwd<<2)| (uint64_t)code) & mask;
                            rc = (rc>>2) | ((uint64_t)(3-code) << (2*(k-1)));
                            ++run;
                            if (run>=k) table.add(std::min(fwd,rc));
                        }
                    }
                    ++rec;
                }
            }
        }
    }
    std::cerr<<"[assembler] reads="<<total_reads<<" bases="<<total_bases<<" distinct_kmers="<<table.used<<"\n";
    // histogram
    std::vector<uint64_t> hist;
    for (size_t i=0;i<table.keys.size();++i) if (table.keys[i]!=UINT64_MAX) {
        uint32_t c=table.counts[i];
        if (c>=hist.size()) hist.resize(c+1,0);
        hist[c]++;
    }
    int threshold = has_ont ? 1 : 2;
    if (hist.size()>4) {
        int peak_idx=2; uint64_t peak_val=0;
        for (size_t c=2;c<hist.size() && c<=100;++c) if (hist[c]>peak_val){ peak_val=hist[c]; peak_idx=(int)c; }
        if (peak_idx>=3 && peak_val>0) {
            int valley=1; uint64_t vmin=hist[1];
            for (int c=1;c<peak_idx;++c) if (hist[c]<vmin){ vmin=hist[c]; valley=c; }
            threshold = std::min(std::max(valley,1),3);
        }
    }
    std::cerr<<"[assembler] threshold="<<threshold<<" hist1="<<(hist.size()>1?hist[1]:0)<<"\n";
    { std::cerr<<"[assembler] hist:"; for (size_t c=1;c<hist.size() && c<=30;++c) std::cerr<<" "<<c<<":"<<hist[c]; std::cerr<<"\n"; }
    std::vector<std::pair<uint64_t,uint32_t>> solid;
    solid.reserve(table.used/2);
    for (size_t i=0;i<table.keys.size();++i) if (table.keys[i]!=UINT64_MAX && table.counts[i]>=(uint32_t)threshold) solid.emplace_back(table.keys[i], table.counts[i]);
    std::sort(solid.begin(), solid.end(), [](auto&a, auto&b){return a.first<b.first;});
    std::cerr<<"[assembler] solid_kmers="<<solid.size()<<"\n";
    // directed edges
    std::vector<std::pair<uint64_t,uint32_t>> edges;
    edges.reserve(solid.size()*2);
    for (auto &e: solid) {
        edges.emplace_back(e.first, e.second);
        edges.emplace_back(revcomp_kmer(e.first,k), e.second);
    }
    std::sort(edges.begin(), edges.end(), [](auto&a, auto&b){return a.first<b.first;});
    // deduplicate directed edges (should be unique unless palindromic k-mer)
    edges.erase(std::unique(edges.begin(), edges.end(), [](auto&a, auto&b){return a.first==b.first;}), edges.end());
    Graph g = build_graph(edges, k);
    std::cerr<<"[assembler] graph nodes="<<g.nodes.size()<<" edges="<<g.num_edges()<<"\n";
    // tip removal iterations
    for (int iter=0; iter<6; ++iter) {
        auto rem = find_tip_edges(g, 80);
        size_t cnt=0; for(char c: rem) if(c) ++cnt;
        std::cerr<<"[assembler] tip iter "<<iter<<" remove "<<cnt<<"\n";
        if (cnt==0) break;
        std::vector<char> keep(g.num_edges(),1);
        for (size_t i=0;i<rem.size();++i) if(rem[i]) keep[i]=0;
        auto ne = filter_edges(g, keep);
        if (ne.empty()) break;
        g = build_graph(ne, k);
    }
    // bubble removal iterations
    for (int iter=0; iter<3; ++iter) {
        auto rem = find_bubble_edges(g, 100);
        size_t cnt=0; for(char c: rem) if(c) ++cnt;
        std::cerr<<"[assembler] bubble iter "<<iter<<" remove "<<cnt<<"\n";
        if (cnt==0) break;
        std::vector<char> keep(g.num_edges(),1);
        for (size_t i=0;i<rem.size();++i) if(rem[i]) keep[i]=0;
        auto ne = filter_edges(g, keep);
        if (ne.empty()) break;
        g = build_graph(ne, k);
    }
    // unitig extraction
    std::vector<char> visited(g.num_edges(), 0);
    struct Contig{ std::string seq; };
    std::vector<Contig> contigs;
    auto traverse = [&](uint32_t start_edge, std::string& seq) {
        // start_edge is first edge; walk unique continuation
        visited[start_edge]=1;
        seq = decode_kmer(g.edge_key[start_edge], k);
        uint32_t cur = g.edge_dst[start_edge];
        while (g.outdegree(cur)==1 && g.indegree[cur]==1) {
            uint32_t ei = g.out_start[cur];
            if (visited[ei]) break;
            visited[ei]=1;
            seq.push_back(BASES[g.edge_base[ei]]);
            cur = g.edge_dst[ei];
        }
    };
    // first pass: start at branching / dead-end nodes
    for (size_t v=0; v<g.nodes.size(); ++v) {
        if (g.indegree[v]==1 && g.outdegree((uint32_t)v)==1) continue;
        for (uint32_t ei=g.out_start[v]; ei<g.out_start[v+1]; ++ei) {
            if (visited[ei]) continue;
            std::string seq; traverse(ei, seq);
            if (seq.size()>=200) contigs.push_back({std::move(seq)});
        }
    }
    // second pass: cycles
    for (size_t ei=0; ei<g.num_edges(); ++ei) {
        if (visited[ei]) continue;
        std::string seq; traverse(ei, seq);
        if (seq.size()>=200) contigs.push_back({std::move(seq)});
    }
    // deduplicate reverse complements, keep canonical orientation
    std::vector<std::string> uniq;
    uniq.reserve(contigs.size());
    for (auto &c: contigs) {
        std::string rc = revcomp_str(c.seq);
        if (c.seq > rc) continue; // keep only one strand
        uniq.push_back(std::move(c.seq));
    }
    std::sort(uniq.begin(), uniq.end(), [](const std::string&a, const std::string&b){
        if (a.size()!=b.size()) return a.size()>b.size();
        return a<b;
    });
    std::ofstream out(out_path);
    if (!out) { std::cerr<<"cannot write output\n"; return 1; }
    for (size_t i=0;i<uniq.size();++i) {
        out<<">contig_"<<(i+1)<<"_len_"<<uniq[i].size()<<"\n";
        for (size_t p=0;p<uniq[i].size();p+=80) out<<uniq[i].substr(p,80)<<"\n";
    }
    std::cerr<<"[assembler] contigs="<<uniq.size()<<"\n";
    return 0;
}
