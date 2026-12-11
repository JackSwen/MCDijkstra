// mc_endpoint.cpp — convert an external endpoint structure (e.g. the
// antiparallel dimer) into a pipeline pose PDB that matches the reference
// PSF atom-for-atom.
//
// The endpoint file is typically NOT in pipeline format: chains may be named
// differently (A/B instead of P/Q), and Y699 may be an unmodified TYR without
// the phosphate group. This tool:
//   1. superposes the endpoint's fixed chain onto the template's fixed chain
//      (Kabsch), so the endpoint pose lives in the same coordinate frame as
//      all Monte Carlo poses (needed for the pathway graph);
//   2. grafts the phosphate atoms (P O1P O2P O3P H3T) of resid 699 from a
//      donor PTR structure: the donor's TYR/PTR ring atoms are least-squares
//      fitted onto the endpoint's TYR 699 ring per chain, and the donor
//      phosphate coordinates are transformed into the endpoint frame;
//   3. writes the pose PDB in the template's exact atom order and prints an
//      mc_log.tsv row on stdout.

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace {

struct Vec3 {
    double x = 0, y = 0, z = 0;
};

struct Atom {
    std::string line;
    std::string chain, resid, name;
    double x = 0, y = 0, z = 0;
};

std::string trim(const std::string& s) {
    std::size_t a = s.find_first_not_of(" \t");
    if (a == std::string::npos) return "";
    std::size_t b = s.find_last_not_of(" \t");
    return s.substr(a, b - a + 1);
}

bool readPdb(const std::string& path, std::vector<Atom>& atoms) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "ERROR: cannot open " << path << "\n";
        return false;
    }
    std::string line;
    while (std::getline(in, line)) {
        if (line.size() < 54) continue;
        std::string rec = line.substr(0, 6);
        if (rec != "ATOM  " && rec != "HETATM") continue;
        Atom a;
        a.line = line;
        a.name = trim(line.substr(12, 4));
        a.chain = trim(line.substr(21, 1));
        if (a.chain.empty()) a.chain = "X";
        a.resid = trim(line.substr(22, 4));
        a.x = std::strtod(line.substr(30, 8).c_str(), nullptr);
        a.y = std::strtod(line.substr(38, 8).c_str(), nullptr);
        a.z = std::strtod(line.substr(46, 8).c_str(), nullptr);
        atoms.push_back(a);
    }
    if (atoms.empty()) {
        std::cerr << "ERROR: no atoms in " << path << "\n";
        return false;
    }
    return true;
}

std::string key(const std::string& chain, const std::string& resid,
                const std::string& name) {
    return chain + "|" + resid + "|" + name;
}

struct Kabsch {
    double R[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    double t[3] = {0, 0, 0};
    double rmsd = -1.0;
};

// Horn's quaternion method (Jacobi eigen on the 4x4 K matrix).
bool fit(const std::vector<Vec3>& a, const std::vector<Vec3>& b, Kabsch& out) {
    const std::size_t n = a.size();
    if (n < 3) return false;
    Vec3 ca, cb;
    for (std::size_t i = 0; i < n; ++i) {
        ca.x += a[i].x; ca.y += a[i].y; ca.z += a[i].z;
        cb.x += b[i].x; cb.y += b[i].y; cb.z += b[i].z;
    }
    ca.x /= n; ca.y /= n; ca.z /= n;
    cb.x /= n; cb.y /= n; cb.z /= n;

    double H[3][3] = {};
    for (std::size_t i = 0; i < n; ++i) {
        double ax = a[i].x - ca.x, ay = a[i].y - ca.y, az = a[i].z - ca.z;
        double bx = b[i].x - cb.x, by = b[i].y - cb.y, bz = b[i].z - cb.z;
        H[0][0] += ax * bx; H[0][1] += ax * by; H[0][2] += ax * bz;
        H[1][0] += ay * bx; H[1][1] += ay * by; H[1][2] += ay * bz;
        H[2][0] += az * bx; H[2][1] += az * by; H[2][2] += az * bz;
    }

    double K[4][4];
    K[0][0] = H[0][0] + H[1][1] + H[2][2];
    K[0][1] = H[1][2] - H[2][1];
    K[0][2] = H[2][0] - H[0][2];
    K[0][3] = H[0][1] - H[1][0];
    K[1][1] = H[0][0] - H[1][1] - H[2][2];
    K[1][2] = H[0][1] + H[1][0];
    K[1][3] = H[2][0] + H[0][2];
    K[2][2] = -H[0][0] + H[1][1] - H[2][2];
    K[2][3] = H[1][2] + H[2][1];
    K[3][3] = -H[0][0] - H[1][1] + H[2][2];
    K[1][0] = K[0][1]; K[2][0] = K[0][2]; K[3][0] = K[0][3];
    K[2][1] = K[1][2]; K[3][1] = K[1][3]; K[3][2] = K[2][3];

    double V[4][4] = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0;
        for (int p = 0; p < 4; ++p)
            for (int q = p + 1; q < 4; ++q)
                off += K[p][q] * K[p][q];
        if (off < 1e-24) break;
        for (int p = 0; p < 4; ++p) {
            for (int q = p + 1; q < 4; ++q) {
                if (std::fabs(K[p][q]) < 1e-16) continue;
                double th = 0.5 * std::atan2(2 * K[p][q], K[q][q] - K[p][p]);
                double c = std::cos(th), s = std::sin(th);
                double kip = K[p][p], kiq = K[p][q], kqp = K[q][p], kqq = K[q][q];
                K[p][p] = c * c * kip - 2 * s * c * kqp + s * s * kqq;
                K[q][q] = s * s * kip + 2 * s * c * kqp + c * c * kqq;
                K[p][q] = K[q][p] = 0.0;
                for (int k = 0; k < 4; ++k) {
                    if (k == p || k == q) continue;
                    double kkp = K[k][p], kkq = K[k][q];
                    K[k][p] = c * kkp - s * kkq;
                    K[k][q] = s * kkp + c * kkq;
                    K[p][k] = K[k][p];
                    K[q][k] = K[k][q];
                }
                for (int k = 0; k < 4; ++k) {
                    double vkp = V[k][p], vkq = V[k][q];
                    V[k][p] = c * vkp - s * vkq;
                    V[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }

    int mi = 0;
    for (int i = 1; i < 4; ++i)
        if (K[i][i] > K[mi][mi]) mi = i;
    double qw = V[0][mi], qx = V[1][mi], qy = V[2][mi], qz = V[3][mi];
    out.R[0] = 1 - 2 * (qy * qy + qz * qz);
    out.R[1] = 2 * (qx * qy - qw * qz);
    out.R[2] = 2 * (qx * qz + qw * qy);
    out.R[3] = 2 * (qx * qy + qw * qz);
    out.R[4] = 1 - 2 * (qx * qx + qz * qz);
    out.R[5] = 2 * (qy * qz - qw * qx);
    out.R[6] = 2 * (qx * qz - qw * qy);
    out.R[7] = 2 * (qy * qz + qw * qx);
    out.R[8] = 1 - 2 * (qx * qx + qy * qy);

    for (int i = 0; i < 3; ++i) {
        out.t[i] = (i == 0 ? cb.x : i == 1 ? cb.y : cb.z);
        double rc = out.R[i * 3] * ca.x + out.R[i * 3 + 1] * ca.y +
                    out.R[i * 3 + 2] * ca.z;
        out.t[i] -= rc;
    }

    double sq = 0;
    for (std::size_t i = 0; i < n; ++i) {
        double px = out.R[0] * a[i].x + out.R[1] * a[i].y + out.R[2] * a[i].z + out.t[0];
        double py = out.R[3] * a[i].x + out.R[4] * a[i].y + out.R[5] * a[i].z + out.t[1];
        double pz = out.R[6] * a[i].x + out.R[7] * a[i].y + out.R[8] * a[i].z + out.t[2];
        sq += (px - b[i].x) * (px - b[i].x) +
              (py - b[i].y) * (py - b[i].y) +
              (pz - b[i].z) * (pz - b[i].z);
    }
    out.rmsd = std::sqrt(sq / n);
    return true;
}

void apply(const Kabsch& k, const Vec3& in, Vec3& out) {
    out.x = k.R[0] * in.x + k.R[1] * in.y + k.R[2] * in.z + k.t[0];
    out.y = k.R[3] * in.x + k.R[4] * in.y + k.R[5] * in.z + k.t[1];
    out.z = k.R[6] * in.x + k.R[7] * in.y + k.R[8] * in.z + k.t[2];
}

// inverse transform (maps from the fit target frame back to the source frame)
void applyInverse(const Kabsch& k, const Vec3& in, Vec3& out) {
    double dx = in.x - k.t[0], dy = in.y - k.t[1], dz = in.z - k.t[2];
    out.x = k.R[0] * dx + k.R[3] * dy + k.R[6] * dz;
    out.y = k.R[1] * dx + k.R[4] * dy + k.R[7] * dz;
    out.z = k.R[2] * dx + k.R[5] * dy + k.R[8] * dz;
}

}  // namespace

int main(int argc, char** argv) {
    std::string tmpl, endpoint, graft, out, name = "endpoint";
    std::string efixed = "A", emoving = "B", tfixed = "P", tmoving = "Q";
    std::string targetResid = "699";
    int step2 = 0;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> const char* {
            if (i + 1 >= argc) {
                std::cerr << "ERROR: " << a << " needs a value\n";
                std::exit(1);
            }
            return argv[++i];
        };
        if (a == "--template") tmpl = next();
        else if (a == "--endpoint") endpoint = next();
        else if (a == "--graft") graft = next();
        else if (a == "--out") out = next();
        else if (a == "--name") name = next();
        else if (a == "--step2") step2 = std::atoi(next());
        else if (a == "--endpoint-fixed-chain") efixed = next();
        else if (a == "--endpoint-moving-chain") emoving = next();
        else if (a == "--fixed-chain") tfixed = next();
        else if (a == "--moving-chain") tmoving = next();
        else if (a == "--target-resid") targetResid = next();
        else if (a == "-h" || a == "--help") {
            std::cout <<
                "Usage: " << argv[0] << " --template T.pdb --endpoint E.pdb "
                "[--graft G.pdb] --out OUT.pdb [--name N]\n"
                "Converts endpoint structure E into a pipeline pose matching "
                "template T's atom order.\n"
                "  --template <pdb>   pipeline template (psfgen extended PDB, chains P/Q)\n"
                "  --endpoint <pdb>   endpoint structure (e.g. antiparallel dimer, chains A/B)\n"
                "  --graft <pdb>      donor with PTR at the target resid; its phosphate\n"
                "                      atoms are grafted onto the endpoint's TYR ring\n"
                "                      (required if the endpoint lacks the phosphate)\n"
                "  --out <pdb>        output pose PDB\n"
                "  --name <n>         pose name used in the printed mc_log row (default: endpoint)\n"
                "  --endpoint-fixed-chain / --endpoint-moving-chain (default A / B)\n"
                "  --fixed-chain / --moving-chain (template chains, default P / Q)\n";
            return 0;
        } else {
            std::cerr << "ERROR: unknown option " << a << "\n";
            return 1;
        }
    }
    if (tmpl.empty() || endpoint.empty() || out.empty()) {
        std::cerr << "ERROR: --template, --endpoint and --out are required\n";
        return 1;
    }

    std::vector<Atom> T, E, G;
    if (!readPdb(tmpl, T) || !readPdb(endpoint, E)) return 1;
    bool hasGraft = !graft.empty();
    if (hasGraft && !readPdb(graft, G)) return 1;

    // endpoint coords by key (chain|resid|name)
    std::map<std::string, Vec3> ecoord;
    for (const Atom& a : E) {
        Vec3 v{a.x, a.y, a.z};
        ecoord[key(a.chain, a.resid, a.name)] = v;
    }

    // grafted phosphate: per endpoint chain, fit endpoint TYR ring onto a
    // donor PTR ring, then transform donor phosphate atoms into the endpoint
    // frame. Stored under key endpointChain|targetResid|donorAtomName.
    std::map<std::string, Vec3> grafted;
    if (hasGraft) {
        const char* ringNames[] = {"OH", "CZ", "CE1", "CE2", "CD1", "CD2", "CG"};
        const char* phosNames[] = {"P", "O1P", "O2P", "O3P", "H3T"};
        const char* chains[] = {efixed.c_str(), emoving.c_str()};
        for (const char* ec : chains) {
            std::vector<Vec3> ering, dring;
            bool ok = true;
            for (const char* rn : ringNames) {
                auto ei = ecoord.find(key(ec, targetResid, rn));
                Vec3 dv;
                bool found = false;
                for (const Atom& a : G) {
                    if (a.chain == ec && a.resid == targetResid && a.name == rn) {
                        dv = {a.x, a.y, a.z};
                        found = true;
                        break;
                    }
                }
                if (ei == ecoord.end() || !found) { ok = false; break; }
                ering.push_back(ei->second);
                dring.push_back(dv);
            }
            if (!ok) {
                std::cerr << "ERROR: cannot find the complete TYR/PTR ring at resid "
                          << targetResid << " of chain " << ec
                          << " in endpoint and/or graft donor\n";
                return 1;
            }
            Kabsch k;
            if (!fit(ering, dring, k)) {
                std::cerr << "ERROR: ring fit failed for chain " << ec << "\n";
                return 1;
            }
            std::cout << "Graft ring fit chain " << ec << ": RMSD "
                      << k.rmsd << " A over " << ering.size() << " atoms\n";
            for (const char* pn : phosNames) {
                bool found = false;
                Vec3 src;
                for (const Atom& a : G) {
                    if (a.chain == ec && a.resid == targetResid && a.name == pn) {
                        src = {a.x, a.y, a.z};
                        found = true;
                        break;
                    }
                }
                if (!found) {
                    std::cerr << "ERROR: graft donor lacks atom " << pn
                              << " at resid " << targetResid << " chain " << ec << "\n";
                    return 1;
                }
                Vec3 dst;
                // the ring fit maps endpoint -> donor, so bring the donor
                // phosphate back into the endpoint frame with the inverse
                applyInverse(k, src, dst);
                grafted[key(ec, targetResid, pn)] = dst;
            }
        }
    }

    // whole-chain superposition: endpoint fixed chain -> template fixed chain
    std::vector<Vec3> ea, ta;
    for (const Atom& a : E) {
        if (a.chain != efixed) continue;
        if (a.resid == targetResid) continue;  // 699 differs (TYR vs PTR)
        bool found = false;
        for (const Atom& b : T) {
            if (b.chain == tfixed && b.resid == a.resid && b.name == a.name) {
                ta.push_back({b.x, b.y, b.z});
                found = true;
                break;
            }
        }
        if (!found) continue;
        ea.push_back({a.x, a.y, a.z});
    }
    if (ea.size() < 100) {
        std::cerr << "ERROR: too few common atoms for the chain superposition ("
                  << ea.size() << ")\n";
        return 1;
    }
    Kabsch full;
    if (!fit(ea, ta, full)) {
        std::cerr << "ERROR: chain superposition failed\n";
        return 1;
    }
    std::cout << "Chain superposition (" << efixed << "->" << tfixed << "): RMSD "
              << full.rmsd << " A over " << ea.size() << " atoms\n";

    // transform endpoint coords + grafted phosphate into the template frame
    std::map<std::string, Vec3> tcoord;
    for (const auto& [k, v] : ecoord) {
        Vec3 w;
        apply(full, v, w);
        tcoord[k] = w;
    }
    for (const auto& [k, v] : grafted) {
        Vec3 w;
        apply(full, v, w);
        grafted[k] = w;
    }

    // build the pose: iterate template atoms in order
    std::ofstream fout(out);
    if (!fout) {
        std::cerr << "ERROR: cannot write " << out << "\n";
        return 1;
    }
    // HIS tautomer handling: the endpoint may be built with HIS->HSE (proton
    // on NE2, atom HE2) while the template uses HSD (proton on ND1, atom
    // HD1). Copying HE2's coordinates onto HD1 would place the proton ~1 A
    // from an unprotonated NE2 (a bad VDW clash), so instead the HD1 proton
    // is rebuilt at its chemically correct position: 1.0 A from ND1 along
    // the bisector of the ND1-CG and ND1-CE1 bonds.
    auto lookup = [&](const std::string& ch, const std::string& resid,
                      const std::string& name) -> const Vec3* {
        auto it = tcoord.find(key(ch, resid, name));
        if (it != tcoord.end()) return &it->second;
        if (name == "HE2") {
            it = tcoord.find(key(ch, resid, "HD1"));
            if (it != tcoord.end()) return &it->second;
        }
        return nullptr;
    };
    auto rebuildHD1 = [&](const std::string& ch, const std::string& resid,
                          Vec3& out) -> bool {
        if (tcoord.find(key(ch, resid, "HD1")) != tcoord.end()) return false;
        if (tcoord.find(key(ch, resid, "HE2")) == tcoord.end()) return false;
        const Vec3* nd1 = lookup(ch, resid, "ND1");
        const Vec3* cg = lookup(ch, resid, "CG");
        const Vec3* ce1 = lookup(ch, resid, "CE1");
        if (!nd1 || !cg || !ce1) return false;
        Vec3 d1{nd1->x - cg->x, nd1->y - cg->y, nd1->z - cg->z};
        Vec3 d2{nd1->x - ce1->x, nd1->y - ce1->y, nd1->z - ce1->z};
        double n1 = std::sqrt(d1.x * d1.x + d1.y * d1.y + d1.z * d1.z);
        double n2 = std::sqrt(d2.x * d2.x + d2.y * d2.y + d2.z * d2.z);
        if (n1 < 1e-6 || n2 < 1e-6) return false;
        double bx = d1.x / n1 + d2.x / n2;
        double by = d1.y / n1 + d2.y / n2;
        double bz = d1.z / n1 + d2.z / n2;
        double nb = std::sqrt(bx * bx + by * by + bz * bz);
        if (nb < 1e-6) {
            bx = d1.x / n1;
            by = d1.y / n1;
            bz = d1.z / n1;
            nb = 1.0;
        }
        out = {nd1->x + 1.0 * bx / nb, nd1->y + 1.0 * by / nb,
               nd1->z + 1.0 * bz / nb};
        return true;
    };
    char buf[64];
    int missing = 0, replaced = 0;
    for (const Atom& t : T) {
        std::string tch = (t.chain == tfixed) ? efixed : emoving;
        Vec3 v;
        bool found = false;
        if (t.chain == tfixed || t.chain == tmoving) {
            auto gi = grafted.find(key(tch, t.resid, t.name));
            if (gi != grafted.end()) {
                v = gi->second;
                found = true;
            } else if (const Vec3* pv = lookup(tch, t.resid, t.name)) {
                v = *pv;
                found = true;
            } else if (t.name == "HD1" && rebuildHD1(tch, t.resid, v)) {
                found = true;
            }
        }
        if (!found) {
            if (++missing <= 10)
                std::cerr << "WARNING: no endpoint coords for template atom "
                          << key(t.chain, t.resid, t.name) << "\n";
            v = {t.x, t.y, t.z};  // keep template coords as fallback
        } else {
            ++replaced;
        }
        std::snprintf(buf, sizeof buf, "%8.3f%8.3f%8.3f", v.x, v.y, v.z);
        fout << t.line.substr(0, 30) << buf << t.line.substr(54) << "\n";
    }
    fout << "END\n";
    if (missing > 0) {
        std::cerr << "ERROR: " << missing << " template atoms have no endpoint "
                     "coordinates (first 10 listed above)\n";
        return 1;
    }

    // compute centers from the written pose coords
    Vec3 pc2, qc2;
    long np = 0, nq = 0;
    std::ifstream check(out);
    std::string line;
    while (std::getline(check, line)) {
        if (line.size() < 54) continue;
        std::string rec = line.substr(0, 6);
        if (rec != "ATOM  " && rec != "HETATM") continue;
        std::string ch = trim(line.substr(21, 1));
        double x = std::strtod(line.substr(30, 8).c_str(), nullptr);
        double y = std::strtod(line.substr(38, 8).c_str(), nullptr);
        double z = std::strtod(line.substr(46, 8).c_str(), nullptr);
        if (ch == tfixed) { pc2.x += x; pc2.y += y; pc2.z += z; ++np; }
        else if (ch == tmoving) { qc2.x += x; qc2.y += y; qc2.z += z; ++nq; }
    }
    pc2.x /= np; pc2.y /= np; pc2.z /= np;
    qc2.x /= nq; qc2.y /= nq; qc2.z /= nq;
    double dx = pc2.x - qc2.x, dy = pc2.y - qc2.y, dz = pc2.z - qc2.z;
    double dPQ = std::sqrt(dx * dx + dy * dy + dz * dz);

    std::cout << "Wrote " << out << " (" << replaced << " atoms replaced, "
              << "endpoint " << name << ", center distance " << dPQ << " A)\n";
    // mc_log.tsv row (step1=0 marks endpoint/native rows; step2 disambiguates)
    std::printf("endpoint_%s\t0\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t0\tendpoint_%s.pdb\n",
                name.c_str(), step2, qc2.x, qc2.y, qc2.z, dPQ, name.c_str());
    return 0;
}
