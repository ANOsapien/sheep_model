#include <iostream>
#include <vector>
#include <fstream>
#include <random>
#include <cmath>
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <thread>
#include <mutex>
#include <sstream>
using namespace std;
namespace fs = std::filesystem;

// ====== GLOBALS (modifiable at runtime) ======
double v0   = 1.0;
double mu   = 1.0;
double tau  = 1.0;
double R0   = 2.0;
double Req  = 1.0/3.0;
double Frep = 10.0;
double Fadh = 2.0;
double alpha_CF = 0.8;
double dt   = 0.05;
int STEPS   = 25000;
int BURN_IN_STEPS = 20000;
int SAVE_FREQ = 10;
double L;
int nCells;
double cell_size;

struct Particle { double x, y, theta_n, vx, vy; };

// ================= UTILITIES =================
inline void wrap_position(double &x, double &y) {
    if (x < 0) x += L;
    if (x >= L) x -= L;
    if (y < 0) y += L;
    if (y >= L) y -= L;
}
inline void wrap_distance(double &dx, double &dy) {
    if (dx >  L/2) dx -= L;
    if (dx < -L/2) dx += L;
    if (dy >  L/2) dy -= L;
    if (dy < -L/2) dy += L;
}
inline int mod_wrap(int idx, int m) {
    int r = idx % m;
    if (r < 0) r += m;
    return r;
}

// ================= CORE FUNCTIONS =================
vector<Particle> initialize(int N, mt19937 &rng) {
    int nSide = ceil(sqrt(N));
    double dx = L / nSide;
    uniform_real_distribution<double> ang(0.0, 2.0 * acos(-1.0));
    vector<Particle> P(N);
    int idx = 0;
    for (int i = 0; i < nSide && idx < N; i++)
        for (int j = 0; j < nSide && idx < N; j++, idx++) {
            P[idx].x = (i + 0.5)*dx;
            P[idx].y = (j + 0.5)*dx;
            P[idx].theta_n = ang(rng);
            P[idx].vx = v0 * cos(P[idx].theta_n);
            P[idx].vy = v0 * sin(P[idx].theta_n);
        }
    return P;
}

void build_cell_list(const vector<Particle>& P, vector<vector<int>>& cell_list) {
    int total = nCells*nCells;
    cell_list.assign(total, {});
    for (int i = 0; i < (int)P.size(); i++) {
        int cx = int(P[i].x / cell_size);
        int cy = int(P[i].y / cell_size);
        cx = max(0, min(cx, nCells-1));
        cy = max(0, min(cy, nCells-1));
        cell_list[cy*nCells + cx].push_back(i);
    }
}

void save_snapshot(ofstream &fout, const vector<Particle>& P, int frame) {
    fout << "FRAME " << frame << "\n";
    for (auto &p : P)
        fout << p.x << " " << p.y << " " << p.theta_n << " "
             << p.vx << " " << p.vy << "\n";
    fout.flush();
}

// ================= UPDATE STEP =================
void update_step(vector<Particle>& P, double eta, mt19937 &rng, vector<vector<int>>& cell_list) {
    int N = P.size();
    build_cell_list(P, cell_list);
    static vector<pair<double,double>> forces, JCF;
    forces.assign(N, {0,0});
    JCF.assign(N, {0,0});

    uniform_real_distribution<double> noise_dist(-eta*sqrt(dt)/2, eta*sqrt(dt)/2);

    for (int cx = 0; cx < nCells; cx++)
    for (int cy = 0; cy < nCells; cy++) {
        int cindex = cy*nCells + cx;
        for (int ddx = -1; ddx <= 1; ddx++) {
            int ncx = mod_wrap(cx+ddx, nCells);
            for (int ddy = -1; ddy <= 1; ddy++) {
                int ncy = mod_wrap(cy+ddy, nCells);
                int nindex = ncy*nCells + ncx;
                for (int i : cell_list[cindex])
                for (int j : cell_list[nindex]) {
                    if (i >= j) continue;
                    double dx = P[j].x - P[i].x, dy = P[j].y - P[i].y;
                    wrap_distance(dx, dy);
                    double d2 = dx*dx + dy*dy;
                    if (d2 > R0*R0 || d2 < 1e-24) continue;
                    double d = sqrt(d2);
                    double Fmag = (d < Req)
                                  ? Frep*(d - Req)/Req
                                  : -Fadh*(d - Req)/(R0 - Req);
                    double invd = 1.0/d, Fx = Fmag*dx*invd, Fy = Fmag*dy*invd;
                    forces[i].first += Fx; forces[i].second += Fy;
                    forces[j].first -= Fx; forces[j].second -= Fy;

                    // Contact force (chirality)
                    double dxn = dx/d, dyn = dy/d;
                    double qjx = cos(P[j].theta_n), qjy = sin(P[j].theta_n);
                    double dot = dxn*qjx + dyn*qjy;
                    double weight = 0.5*(1.0 + dot);
                    JCF[i].first += weight * dxn;
                    JCF[i].second += weight * dyn;
                }
            }
        }
    }

    for (int i = 0; i < N; i++) {
        double sx = v0*cos(P[i].theta_n), sy = v0*sin(P[i].theta_n);
        P[i].vx = mu*(sx + forces[i].first);
        P[i].vy = mu*(sy + forces[i].second);
    }

    for (auto &j : JCF) { j.first *= alpha_CF; j.second *= alpha_CF; }

    vector<double> new_theta(N);
    for (int i = 0; i < N; i++) {
        double vmag = sqrt(P[i].vx*P[i].vx + P[i].vy*P[i].vy);
        double noise = noise_dist(rng);
        double nx = cos(P[i].theta_n), ny = sin(P[i].theta_n);
        double nperp_x = -ny, nperp_y = nx;
        double torque_CF = JCF[i].first*nperp_x + JCF[i].second*nperp_y;
        if (vmag > 1e-12) {
            double vxn = P[i].vx/vmag, vyn = P[i].vy/vmag;
            double cross = nx*vyn - ny*vxn;
            new_theta[i] = P[i].theta_n + dt*((cross + torque_CF)/tau) + noise;
        } else new_theta[i] = P[i].theta_n + dt*(torque_CF/tau) + noise;
    }

    for (int i = 0; i < N; i++) {
        P[i].theta_n = new_theta[i];
        P[i].x += P[i].vx*dt;
        P[i].y += P[i].vy*dt;
        wrap_position(P[i].x, P[i].y);
    }
}

// ================= SIMULATION RUN =================
void run_simulation(int N, double rho, double eta, double tau_, double R0_, double Req_,
                    double Frep_, double Fadh_, double alphaCF_, int id) {
    tau = tau_; R0 = R0_; Req = Req_; Frep = Frep_; Fadh = Fadh_; alpha_CF = alphaCF_;

    L = sqrt(N / rho);
    cell_size = R0 * 1.05;
    nCells = max(3, int(floor(L / cell_size)));

    random_device rd; mt19937 rng(rd());
    vector<Particle> P = initialize(N, rng);
    vector<vector<int>> cell_list;

    stringstream folder;
    folder << "results/N" << N << "_rho" << rho
           << "_eta" << eta << "_tau" << tau
           << "_R0" << R0 << "_Req" << Req
           << "_Frep" << Frep << "_Fadh" << Fadh
           << "_alpha" << alphaCF_;
    fs::create_directories(folder.str());
    string filename = folder.str() + "/simulation_data.txt";

    ofstream fout(filename);
    fout << "# Simulation Parameters\n";
    fout << "N="<<N<<" rho="<<rho<<" eta="<<eta<<" tau="<<tau
         <<" R0="<<R0<<" Req="<<Req<<" Frep="<<Frep
         <<" Fadh="<<Fadh<<" alpha_CF="<<alphaCF_<<"\n";

    int frame = 0;
    for (int step = 0; step < STEPS; step++) {
        update_step(P, eta, rng, cell_list);
        if (step >= BURN_IN_STEPS && (step - BURN_IN_STEPS) % SAVE_FREQ == 0)
            save_snapshot(fout, P, frame++);
    }
    fout.close();
    cout << "[Thread " << id << "] Finished " << folder.str() << endl;
}

// ================= MAIN =================
int main() {
    fs::create_directory("results");

    const int N = 1000;
    const double rho = 0.6;
    vector<double> etas = {0.1, 0.4,0.6};
    vector<double> taus = {0.5, 1.0, 2.0};
    vector<double> R0s  = {1.5, 3.0, 4.5};
    vector<double> Fadhs= {0.0, 1.0, 2.0};
    vector<double> alphaCFs = {0.2, 0.5, 0.8, 1.0};
    double Req = 0.5;
    double Frep = 10.0;

    int thread_id = 0;
    vector<thread> workers;

    for (double eta : etas)
    for (double tau : taus)
    for (double R0 : R0s)
    for (double Fadh : Fadhs)
    for (double alphaCF : alphaCFs) {
        workers.emplace_back(run_simulation, N, rho, eta, tau, R0, Req, Frep, Fadh, alphaCF, thread_id++);
        if (workers.size() >= thread::hardware_concurrency()) {
            for (auto &t : workers) t.join();
            workers.clear();
        }
    }
    for (auto &t : workers) t.join();
    cout << "\n✅ All simulations complete.\n";
    return 0;
}
