// mc_path.cpp — Dijkstra-based smoothest-pathway search over the clustered
// Monte Carlo positions (method.docx section 2.1.2).
//
// Input : mmpbsa_cluster.txt (written by mmpbsa_analysis.sh):
//           ID  cx  cy  cz  min_energy  max_energy  name_of_min_energy  name_of_max_energy
//         '#' and empty lines are skipped; a header line starting with "ID"
//         (or "cx") is skipped; extra columns are tolerated.
//         The initial and final states are compiled in (il.txt) and appended
//         as the start and target nodes:
//           initial_frame  -31.4667  -31.7587  14.742   5.582560031
//           last_frame      -0.982287  75.8804  25.3690 -53.3826
//         (positions = mass-weighted COM of the mobile monomer in the
//         antiparallel / parallel dimer structures).
// Graph : nodes = cluster positions of the mobile monomer's mass center
//         (stage-1 Monte Carlo positions; Emin/Emax = min/max energy over
//         the stage-2 rotations at that position).
//         Directed edge i->j when |center_i - center_j| <= cutoff (10 A)
//         AND the barrier rule holds:
//             if Emax_j > Emin_i then Emax_j > Emax_i
//         (disable with --barrier off).
//         Edge weight = |Emin_i - Emin_j|  (smooth-pathway cost).
// Output: path.tsv (clusters + cumulative cost) and path.pdb (multi-model
//         PDB of the min-energy pose of each cluster on the path).
//
// Usage: mc_path [options]
//   --input <tsv>    cluster file (default: mmpbsa_cluster.txt)
//   --outdir <dir>   output directory (default: path)
//   --cutoff <f>     max center distance for a graph edge, Angstrom (default 10)
//   --barrier on|off barrier rule on edges (default: on, as in method.docx)
//   --no-pdb         skip path.pdb (write only path.tsv)
//   --from <spec>    start: cluster index (1-based), pose name, or x,y,z (nearest node)
//   --to <spec>      target: same forms as --from
//   (defaults: --from = initial state, --to = final state)

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <queue>
#include <sstream>
#include <string>
#include <vector>

namespace {

struct Node {
    int id = 0;
    double x = 0.0, y = 0.0, z = 0.0;
    double emin = 0.0, emax = 0.0;
    std::string nameMin, nameMax;
};

// initial / final states from il.txt (position = mass-weighted COM of the
// mobile monomer; energy = binding free energy)
struct StateNode {
    double x, y, z, e;
    const char* name;
};
constexpr StateNode INITIAL_STATE{-31.4667, -31.7587, 14.742, 5.582560031, "initial"};
constexpr StateNode FINAL_STATE{-0.982287, 75.8804, 25.3690, -53.3826, "last"};

struct Options {
    std::string input = "mmpbsa_cluster.txt";
    std::string outdir = "path";
    double cutoff = 10.0;
    bool barrier = true;
    bool pdb = true;
    std::string from;  // empty -> built-in initial state
    std::string to;    // empty -> built-in final state
};

void printUsage(const char* prog) {
    std::cout <<
        "Usage: " << prog << " [options]\n"
        "Options:\n"
        "  --input <tsv>    cluster file from mmpbsa_analysis.sh\n"
        "                   (default: mmpbsa_cluster.txt)\n"
        "  --outdir <dir>   output directory (default: path)\n"
        "  --cutoff <f>     max center distance for a graph edge, Angstrom (default 10)\n"
        "  --barrier on|off barrier rule on edges (default: on)\n"
        "  --no-pdb         skip path.pdb (write only path.tsv)\n"
        "  --from <spec>    start: cluster index (1-based), pose name, or x,y,z\n"
        "  --to <spec>      target: same forms as --from\n"
        "  (defaults: --from = built-in initial state,\n"
        "             --to   = built-in final state, from il.txt)\n";
}

bool parseArgs(int argc, char** argv, Options& o) {
    auto need = [&](int& i, const char* name) -> bool {
        if (i + 1 >= argc) {
            std::cerr << "ERROR: " << name << " needs a value\n";
            return false;
        }
        ++i;
        return true;
    };
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--input" || a == "--energy") { if (!need(i, a.c_str())) return false; o.input = argv[i]; }
        else if (a == "--outdir") { if (!need(i, a.c_str())) return false; o.outdir = argv[i]; }
        else if (a == "--cutoff") { if (!need(i, a.c_str())) return false; o.cutoff = std::atof(argv[i]); }
        else if (a == "--barrier") {
            if (!need(i, a.c_str())) return false;
            std::string v = argv[i];
            if (v == "on" || v == "1" || v == "true") o.barrier = true;
            else if (v == "off" || v == "0" || v == "false") o.barrier = false;
            else { std::cerr << "ERROR: --barrier expects on|off\n"; return false; }
        }
        else if (a == "--no-pdb") { o.pdb = false; }
        else if (a == "--from") { if (!need(i, a.c_str())) return false; o.from = argv[i]; }
        else if (a == "--to") { if (!need(i, a.c_str())) return false; o.to = argv[i]; }
        else if (a == "-h" || a == "--help") { printUsage(argv[0]); return false; }
        else { std::cerr << "ERROR: unknown option " << a << "\n"; return false; }
    }
    return true;
}

bool parseClusterTsv(const std::string& path, std::vector<Node>& nodes) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "ERROR: cannot open " << path << "\n";
        return false;
    }
    std::string line;
    bool first = true;
    bool stateSeen = false;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> tok;
        std::istringstream ss(line);
        std::string t;
        while (ss >> t) tok.push_back(t);
        if (tok.empty()) continue;
        if (first) {
            first = false;
            if (tok[0] == "ID" || tok[0] == "cx" || tok[0] == "distance" || tok[0] == "pose_id") continue;  // header
        }
        if (tok.size() < 5) continue;  // malformed row
        Node n;
        n.id = (int)std::strtol(tok[0].c_str(), nullptr, 10);
        n.x = std::atof(tok[1].c_str());
        n.y = std::atof(tok[2].c_str());
        n.z = std::atof(tok[3].c_str());
        n.emin = std::atof(tok[4].c_str());
        if (tok.size() >= 8) {
            n.emax = std::atof(tok[5].c_str());
            n.nameMin = tok[6];
            n.nameMax = tok[7];
        } else {
            // initial / final state rows carry a single energy
            n.emax = n.emin;
            n.nameMin = n.nameMax = stateSeen ? "last" : "initial";
            stateSeen = true;
        }
        if (!std::isfinite(n.emin) || !std::isfinite(n.emax)) continue;
        nodes.push_back(n);
    }
    if (nodes.empty()) {
        std::cerr << "ERROR: no valid clusters in " << path << "\n";
        return false;
    }
    return true;
}

// Structure of a node, tried in order:
//   <input_dir>/<name>/lastframe.pdb   (minimized last frame, old layout)
//   <input_dir>/<name>.pdb             (pose copied next to the cluster file)
//   <input_dir>/../mcpose/mcpose_*/<name>.pdb   (raw accepted MC poses)
bool findPdb(const std::filesystem::path& inputDir, const std::string& name,
             std::filesystem::path& found) {
    std::error_code ec;
    std::filesystem::path p = inputDir / name / "lastframe.pdb";
    if (std::filesystem::exists(p, ec)) { found = p; return true; }
    p = inputDir / (name + ".pdb");
    if (std::filesystem::exists(p, ec)) { found = p; return true; }
    std::filesystem::path mcposeDir = inputDir.parent_path() / "mcpose";
    for (std::filesystem::directory_iterator it(mcposeDir, ec), end; !ec && it != end; it.increment(ec)) {
        if (!it->is_directory(ec)) continue;
        if (it->path().filename().string().rfind("mcpose_", 0) != 0) continue;
        p = it->path() / (name + ".pdb");
        if (std::filesystem::exists(p, ec)) { found = p; return true; }
    }
    return false;
}

// --from/--to spec: cluster ID (the line ID column), a pose name (min or
// max name of a cluster), or "x,y,z" coordinates -> nearest cluster
int resolveNode(const std::vector<Node>& nodes, const std::string& spec) {
    if (spec.empty()) return -1;
    char* end = nullptr;
    long idx = std::strtol(spec.c_str(), &end, 10);
    if (end && *end == '\0') {
        for (std::size_t i = 0; i < nodes.size(); ++i)
            if (nodes[i].id == (int)idx) return (int)i;
        return -1;
    }
    if (spec.find(',') != std::string::npos) {
        double x, y, z;
        char c1, c2;
        std::istringstream ss(spec);
        if (ss >> x >> c1 >> y >> c2 >> z) {
            double best = std::numeric_limits<double>::infinity();
            int bi = -1;
            for (std::size_t i = 0; i < nodes.size(); ++i) {
                double dx = nodes[i].x - x, dy = nodes[i].y - y, dz = nodes[i].z - z;
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < best) { best = d2; bi = (int)i; }
            }
            return bi;
        }
        return -1;
    }
    for (std::size_t i = 0; i < nodes.size(); ++i)
        if (nodes[i].nameMin == spec || nodes[i].nameMax == spec) return (int)i;
    return -1;
}

}  // namespace

int main(int argc, char** argv) {
    Options o;
    if (!parseArgs(argc, argv, o)) return 1;

    std::vector<Node> nodes;
    if (!parseClusterTsv(o.input, nodes)) return 1;

    // append the initial and final states (il.txt) as start / target nodes
    int maxId = 0;
    for (const Node& n : nodes) maxId = std::max(maxId, n.id);
    auto addState = [&](const StateNode& s, int id) {
        Node n;
        n.id = id;
        n.x = s.x; n.y = s.y; n.z = s.z;
        n.emin = n.emax = s.e;
        n.nameMin = n.nameMax = s.name;
        nodes.push_back(n);
    };
    addState(INITIAL_STATE, 0);
    addState(FINAL_STATE, maxId + 1);
    const int initialIdx = (int)nodes.size() - 2;
    const int finalIdx = (int)nodes.size() - 1;

    int start = -1, target = -1;
    if (!o.from.empty()) {
        start = resolveNode(nodes, o.from);
        if (start < 0) {
            std::cerr << "ERROR: --from '" << o.from << "' does not match any cluster\n";
            return 1;
        }
    }
    if (!o.to.empty()) {
        target = resolveNode(nodes, o.to);
        if (target < 0) {
            std::cerr << "ERROR: --to '" << o.to << "' does not match any cluster\n";
            return 1;
        }
    }

    if (start < 0) start = initialIdx;                         // initial state (il.txt)
    if (target < 0) target = finalIdx;                         // final state (il.txt)

    std::cout << "Nodes             : " << nodes.size() << "\n";
    std::cout << "Start (initial)   : " << nodes[start].id << " (" << nodes[start].nameMin
              << ") E=" << nodes[start].emin << "\n";
    std::cout << "Target (last)     : " << nodes[target].id << " (" << nodes[target].nameMin
              << ") E=" << nodes[target].emin << "\n";
    std::cout << "Barrier rule      : " << (o.barrier ? "on" : "off") << "\n";

    const std::size_t N = nodes.size();
    std::vector<std::vector<std::pair<int, double>>> adj(N);
    double c2 = o.cutoff * o.cutoff;
    long long edges = 0;
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = i + 1; j < N; ++j) {
            double dx = nodes[i].x - nodes[j].x;
            double dy = nodes[i].y - nodes[j].y;
            double dz = nodes[i].z - nodes[j].z;
            if (dx * dx + dy * dy + dz * dz > c2) continue;
            double w = std::fabs(nodes[i].emin - nodes[j].emin);
            bool fwd = true, bwd = true;
            if (o.barrier) {
                // i -> j allowed unless (Emax_j > Emin_i and Emax_j <= Emax_i)
                fwd = nodes[j].emax <= nodes[i].emin || nodes[j].emax > nodes[i].emax;
                bwd = nodes[i].emax <= nodes[j].emin || nodes[i].emax > nodes[j].emax;
            }
            if (fwd) { adj[i].push_back({(int)j, w}); ++edges; }
            if (bwd) { adj[j].push_back({(int)i, w}); ++edges; }
        }
    }
    std::cout << "Graph edges       : " << edges << "\n";

    // Dijkstra
    const double INF = std::numeric_limits<double>::infinity();
    std::vector<double> dist(N, INF);
    std::vector<int> prev(N, -1);
    using PQ = std::pair<double, int>;
    std::priority_queue<PQ, std::vector<PQ>, std::greater<PQ>> pq;
    dist[start] = 0.0;
    pq.push({0.0, start});
    while (!pq.empty()) {
        auto [d, u] = pq.top();
        pq.pop();
        if (d > dist[u]) continue;
        for (const auto& [v, w] : adj[u]) {
            if (dist[u] + w < dist[v]) {
                dist[v] = dist[u] + w;
                prev[v] = u;
                pq.push({dist[v], v});
            }
        }
    }

    if (!std::isfinite(dist[target])) {
        std::vector<char> seen(N, 0);
        std::vector<int> stack{start};
        seen[start] = 1;
        int comp = 0;
        while (!stack.empty()) {
            int u = stack.back();
            stack.pop_back();
            ++comp;
            for (const auto& [v, w] : adj[u])
                if (!seen[v]) { seen[v] = 1; stack.push_back(v); }
        }
        std::cerr << "ERROR: target cluster unreachable from start cluster.\n"
                  << "       start component has " << comp << " of " << N
                  << " clusters; try a larger --cutoff or --barrier off.\n";
        return 1;
    }

    std::vector<int> path;
    for (int u = target; u != -1; u = prev[u]) path.push_back(u);
    std::reverse(path.begin(), path.end());

    std::error_code ec;
    std::filesystem::create_directories(o.outdir, ec);
    if (ec) {
        std::cerr << "ERROR: cannot create output directory " << o.outdir << ": "
                  << ec.message() << "\n";
        return 1;
    }
    std::ofstream tsv(o.outdir + "/path.tsv");
    std::ofstream pdb;
    if (o.pdb) pdb.open(o.outdir + "/path.pdb");
    if (!tsv || (o.pdb && !pdb)) {
        std::cerr << "ERROR: cannot write outputs in " << o.outdir << "\n";
        return 1;
    }
    tsv << "rank\tcluster\tcx\tcy\tcz\temin\temax\tcum_cost\tname_min_energy\tname_max_energy\n";
    tsv.setf(std::ios::fixed);
    tsv.precision(4);

    // pdb of each cluster = minimized last frame of its min-energy pose
    // (or the raw MC pose, see findPdb)
    std::filesystem::path inputDir = std::filesystem::absolute(o.input).parent_path();

    int rank = 0;
    for (int u : path) {
        ++rank;
        tsv << rank << '\t' << nodes[u].id << '\t' << nodes[u].x << '\t' << nodes[u].y << '\t'
            << nodes[u].z << '\t' << nodes[u].emin << '\t' << nodes[u].emax << '\t'
            << dist[u] << '\t' << nodes[u].nameMin << '\t' << nodes[u].nameMax << '\n';

        if (!o.pdb) continue;
        std::filesystem::path pdbPath;
        if (!findPdb(inputDir, nodes[u].nameMin, pdbPath)) {
            std::cerr << "WARNING: no structure found for " << nodes[u].nameMin
                      << " (skipped in path.pdb)\n";
            continue;
        }
        std::ifstream src(pdbPath);
        if (!src) {
            std::cerr << "WARNING: cannot read " << pdbPath
                      << " (skipped in path.pdb)\n";
            continue;
        }
        pdb << "MODEL     " << rank << "\n";
        std::string line;
        while (std::getline(src, line)) {
            std::string rec = line.substr(0, 6);
            if (rec == "ATOM  " || rec == "HETATM") pdb << line << "\n";
        }
        pdb << "ENDMDL\n";
    }
    tsv.close();
    if (o.pdb) pdb.close();

    std::cout << "Path length       : " << path.size() << " clusters\n";
    std::cout << "Path total cost   : " << dist[target] << " kcal/mol\n";
    std::cout << "Wrote " << o.outdir << "/path.tsv";
    if (o.pdb) std::cout << " and " << o.outdir << "/path.pdb";
    std::cout << "\n";
    return 0;
}
