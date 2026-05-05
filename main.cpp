// This code was written with help from Claude

#include <bits/stdc++.h>
#include "gurobi_c++.h"

typedef std::vector<double> Coord;

const double EPS = 1e-7; // Tolerance for floating point comparison, matching Gurobi's feasibility tolerance

struct Color {
    int m;
};

struct Client {
    Coord coord;
    int color;
};

struct Facility {
    Coord coord;
};

void read_coord(Coord &coord, int dim) {
    coord.resize(dim);
    for(auto &i : coord) {
        std::cin >> i;
    }
}

double euclidean_dist(const Coord &c1, const Coord &c2, int dim) {
    double a = 0;
    for(int i = 0; i < dim; ++i) {
        a += pow(c1[i] - c2[i], 2);
    }
    return sqrt(a);
}

double dist_p(const Coord &c1, const Coord &c2, int dim, int p) {
    return pow(euclidean_dist(c1, c2, dim), p);
}

inline bool double_eq(const double d1, const double d2) {
    return std::fabs(d1 - d2) < EPS;
}

inline bool double_leq(const double d1, const double d2) {
    return d1 < d2 + EPS;
}

inline bool double_geq(const double d1, const double d2) {
    return d1 > d2 - EPS;
}

bool F_intersect(const std::vector<std::set<std::pair<int,int>>> &F, int i, int j) {
    auto it_i = F[i].begin();
    auto it_j = F[j].begin();

    while(it_i != F[i].end() && it_j != F[j].end()) {
        if((*it_i) == (*it_j)) {
            return true;
        }

        if((*it_i) < (*it_j)) {
            ++it_i;
        } else {
            ++it_j;
        }
    }

    return false;
}

void update_c_star(std::set<int> &c_star, const std::vector<int> &l, const std::vector<std::set<std::pair<int,int>>> &F, const int j) {
    if(c_star.count(j)) {
        return;
    }

    std::vector<int> clients_to_remove;
    for(auto j1 : c_star) {
        if(F_intersect(F, j1, j)) {
            if(l[j1] <= l[j]) {
                return;
            }
            clients_to_remove.push_back(j1);
        }
    }

    for(auto j1 : clients_to_remove) {
        c_star.erase(j1);
    }

    c_star.insert(j);
}

double d_prime_p(const double alpha, const double tau, const int p, const int l) {
    if(l == -2) {
        return -1;
    }

    if(l == -1) {
        return 0;
    }

    return pow(alpha * pow(tau, l), p);
}

/**
 *  num_client num_facility num_color k dim p tau
 * 
 *  m_1 m_2 ... m_{num_color}
 * 
 *  x_1 x_2 ... x_{dim} color_of_client
 * 
 *  y_1 y_2 ... y_{dim}
 * 
*/

int main(int argc, char **argv) {

    GRBEnv env = GRBEnv(true);
    env.set(GRB_IntParam_OutputFlag, 0);
    env.start();

    int num_client, num_facility, num_color, k, dim, p;
    double tau;
    std::cin >> num_client >> num_facility >> num_color >> k >> dim >> p >> tau;

    std::vector<Color> colors(num_color);
    std::vector<Client> clients(num_client);
    std::vector<Facility> facilities(num_facility);

    std::vector<std::vector<int>> color_to_clients(num_color);

    for(auto &color : colors) {
        std::cin >> color.m;
    }

    for(int i = 0; i < num_client; ++i) {
        Client &client = clients[i];
        read_coord(client.coord, dim);
        std::cin >> client.color;

        color_to_clients[client.color].push_back(i);
    }

    for(auto &facility : facilities) {
        read_coord(facility.coord, dim);
    }

    double mn_euclid_dist = std::numeric_limits<double>::max();
    std::vector<std::vector<double>> euclid_d(num_facility, std::vector<double>(num_client));
    for(int i = 0; i < num_facility; ++i) {
        for(int j = 0; j < num_client; ++j) {
            euclid_d[i][j] = euclidean_dist(facilities[i].coord, clients[j].coord, dim);
            if(euclid_d[i][j] > EPS) {
                mn_euclid_dist = std::min(mn_euclid_dist, euclid_d[i][j]);
            }
        }
    }

    double scale_factor = 1.0;
    if(mn_euclid_dist < 1.0 - EPS && mn_euclid_dist > EPS) {
        scale_factor = 1.0 / mn_euclid_dist;
        for(int i = 0; i < num_facility; ++i) {
            for(int j = 0; j < num_client; ++j) {
                euclid_d[i][j] *= scale_factor;
            }
        }
    }

    std::vector<std::vector<double>> d(num_facility, std::vector<double>(num_client));
    for(int i = 0; i < num_facility; ++i) {
        for(int j = 0; j < num_client; ++j) {
            d[i][j] = pow(euclid_d[i][j], p);
        }
    }

    std::vector<std::vector<GRBVar>> lp1_xs(num_facility, std::vector<GRBVar>(num_client));
    std::vector<GRBVar> lp1_ys(num_facility);

    GRBModel lp1 = GRBModel(env);

    for(int i = 0; i < num_facility; ++i) {
        for(int j = 0; j < num_client; ++j) {
            // std::string var_name = "x " + std::to_string(i) + " " + std::to_string(j);
            lp1_xs[i][j] = lp1.addVar(0.0, 
                                         1.0, 
                                         d[i][j],
                                         GRB_CONTINUOUS);
                                        //  var_name);
        }
    }

    for(int i = 0; i < num_facility; ++i) {
        // std::string var_name = "y " + std::to_string(i);
        lp1_ys[i] = lp1.addVar(0.0, 1.0, 0.0, GRB_CONTINUOUS); //, var_name);
    }

    std::vector<double> one_coeffs(num_facility, 1.0);
    std::vector<GRBVar> client_xs(num_facility);
    for(int j = 0; j < num_client; ++j) {
        for(int i = 0; i < num_facility; ++i) {
            client_xs[i] = lp1_xs[i][j];
        }

        GRBLinExpr expr {};
        expr.addTerms(one_coeffs.data(), client_xs.data(), num_facility);

        lp1.addConstr(expr <= 1.0);
    }

    for(int i = 0; i < num_facility; ++i) {
        for(int j = 0; j < num_client; ++j) {
            lp1.addConstr(lp1_xs[i][j] <= lp1_ys[i]);
        }
    }

    for(int a = 0; a < num_color; ++a) {
        std::vector<GRBVar> color_xs {};
        for(int i = 0; i < num_facility; ++i) {
            for(const auto j : color_to_clients[a]) {
                color_xs.push_back(lp1_xs[i][j]);
            }
        }

        one_coeffs.resize(color_xs.size(), 1.0);

        GRBLinExpr expr {};
        expr.addTerms(one_coeffs.data(), color_xs.data(), color_xs.size());

        lp1.addConstr(expr >= colors[a].m);
    }

    one_coeffs.resize(num_facility, 1.0);
    GRBLinExpr expr {};
    expr.addTerms(one_coeffs.data(), lp1_ys.data(), num_facility);
    lp1.addConstr(expr <= k);

    lp1.optimize();

    if (lp1.get(GRB_IntAttr_Status) != GRB_OPTIMAL) {
        std::cout << "Linear optimizer finds no feasible real solutions, there is likely no feasible solution\n"
                     "Please check that there are enough clients of each color in the input\n";
        return 0;
    }

    double ln_tau = std::log(tau);
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dis(0, ln_tau);
    double ln_a = dis(gen), a = std::exp(ln_a);

    std::vector<std::vector<int>> d_prime_l(num_facility, std::vector<int>(num_client));

    for(int i = 0; i < num_facility; ++i) {
        for(int j = 0; j < num_client; ++j) {
            if(euclid_d[i][j] < EPS) {
                d_prime_l[i][j] = -1;
            } else {
                d_prime_l[i][j] = (int)(std::ceil((std::log(euclid_d[i][j]) - ln_a) / ln_tau));
            }
        }
    }

    std::vector<std::set<std::pair<int,int>>> F(num_client);
    std::vector<int> num_colocated_facilities(num_facility);
    std::vector<int> l(num_client, -2);

    for(int i = 0; i < num_facility; ++i) {
        std::vector<int> j_in_increasing_xij_order(num_client);
        std::iota(j_in_increasing_xij_order.begin(), j_in_increasing_xij_order.end(), 0);
        std::sort(j_in_increasing_xij_order.begin(), j_in_increasing_xij_order.end(), [&](int j1, int j2) { 
                                            return lp1_xs[i][j1].get(GRB_DoubleAttr_X) < lp1_xs[i][j2].get(GRB_DoubleAttr_X); 
                                        });

        double prev_x = 0.0;
        bool first_nonzero = true;
        for(int j_idx = 0; j_idx < num_client; ++j_idx) {
            int j = j_in_increasing_xij_order[j_idx];
            double curr_x = lp1_xs[i][j].get(GRB_DoubleAttr_X);

            if (curr_x < EPS) {
                continue;
            }

            if(first_nonzero || !double_eq(curr_x, prev_x)) {
                num_colocated_facilities[i]++;
                first_nonzero = false;
            }

            for(int k = 0; k < num_colocated_facilities[i]; ++k) {
                F[j].insert({i, k});
            }

            l[j] = std::max(l[j], d_prime_l[i][j]);

            prev_x = curr_x;
        }
   }

    std::set<int> c_full, c_part, c_star;

    for(int j = 0; j < num_client; ++j) {
        c_part.insert(j);
    }

    std::set<int> facilities_to_open;

    while(1) {
        GRBModel lp_iter = GRBModel(env);

        lp_iter.set(GRB_IntParam_Method, 1); // dual simplex to force a vertex point solution

        std::map<std::pair<int,int>, GRBVar> y;

        for(int i = 0; i < num_facility; ++i) {
            for(int i1 = 0; i1 < num_colocated_facilities[i]; ++i1) {
                // std::string var_name = "y " + std::to_string(i) + " " + std::to_string(i1);
                std::pair<int,int> i2 = {i, i1};
                double obj = 0.0;
                for(auto j : c_part) {
                    if(F[j].count(i2)) {
                        obj += d_prime_p(a, tau, p, d_prime_l[i][j]);
                    }
                }

                for(auto j : c_full) {
                    if(F[j].count(i2)) {
                        obj += d_prime_p(a, tau, p, d_prime_l[i][j]) - d_prime_p(a, tau, p, l[j]);
                    }
                }

                y[i2] = lp_iter.addVar(0.0, 1.0, obj, GRB_CONTINUOUS); //, var_name);
            }
        }

        one_coeffs.resize(y.size(), 1.0);
        std::vector<GRBVar> vars;
        GRBLinExpr expr {};
        for(const auto &[_, var] : y) {
            vars.push_back(var);
        }
        expr.addTerms(one_coeffs.data(), vars.data(), y.size());
        lp_iter.addConstr(expr <= k);

        for(const auto j : c_star) {
            one_coeffs.resize(F[j].size(), 1);
            vars.clear();
            for(const auto &i: F[j]) {
                vars.push_back(y[i]);
            }
            expr.clear();
            expr.addTerms(one_coeffs.data(), vars.data(), F[j].size());
            lp_iter.addConstr(expr == 1.0);
        }

        for(const auto j : c_full) {
            vars.clear();

            for(const auto &[i, i1] : F[j]) {
                if(d_prime_l[i][j] < l[j]) {
                    vars.push_back(y[{i, i1}]);
                }
            }

            if(vars.size()) {
                one_coeffs.resize(vars.size(), 1);
                expr.clear();
                expr.addTerms(one_coeffs.data(), vars.data(), vars.size());
                lp_iter.addConstr(expr <= 1.0);
            }
        }

        for(const auto j : c_part) {
            one_coeffs.resize(F[j].size(), 1);
            vars.clear();
            for(const auto &i : F[j]) {
                vars.push_back(y[i]);
            }
            expr.clear();
            expr.addTerms(one_coeffs.data(), vars.data(), F[j].size());
            lp_iter.addConstr(expr <= 1.0);
        }

        std::vector<int> c_full_g_cnt(num_color);
        std::vector<GRBLinExpr> color_constraints(num_color);

        for(const auto j : c_full) {
            ++c_full_g_cnt[clients[j].color];
        }

        for(const auto j : c_part) {
            for(const auto &i : F[j]) {
                color_constraints[clients[j].color] += y[i];
            }
        }

        for(int g = 0; g < num_color; ++g) {
            lp_iter.addConstr(color_constraints[g] >= colors[g].m - c_full_g_cnt[g]);
        }

        lp_iter.optimize();

        assert((lp_iter.get(GRB_IntAttr_Status) == GRB_OPTIMAL) && "lp iter is unexpectedly unfeasible; this is likely a bug in the program");

        // Check for clients moving from c_part to c_full
        std::vector<int> c_part_to_erase;
        for(const auto j : c_part) {
            double yFj = 0.0;
            for(const auto &i : F[j]) {
                yFj += y[i].get(GRB_DoubleAttr_X);
            }
            if(double_geq(yFj, 1.0)) {
                c_part_to_erase.push_back(j);
                c_full.insert(j);
                update_c_star(c_star, l, F, j);
            }
        }

        bool end = c_part_to_erase.empty();
        for(const auto j : c_part_to_erase) {
            c_part.erase(j);
        }

        // Check for shrinking F_j of clients in c_full
        for(const auto j : c_full) {
            int lj = l[j];

            std::set<int> candidate_levels;
            for(const auto &[i, i1] : F[j]) {
                if(d_prime_l[i][j] < lj) {
                    candidate_levels.insert(d_prime_l[i][j]);
                }
            }

            int best_lj = -3;
            for(int cand_l : candidate_levels) {
                double y_sum = 0.0;
                for(const auto &[i, i1] : F[j]) {
                    // [Bug 1 fix] Use double, not int
                    double y_value = y[{i, i1}].get(GRB_DoubleAttr_X);
                    if(d_prime_l[i][j] <= cand_l) {
                        y_sum += y_value;
                    }
                }
                if(double_geq(y_sum, 1.0)) {
                    best_lj = cand_l;
                    break;
                }
            }

            if(best_lj != -3) {
                end = false;

                l[j] = best_lj;
                std::vector<std::pair<int,int>> Fj_to_erase;
                for(const auto &[i, i1] : F[j]) {
                    if(d_prime_l[i][j] > best_lj) {
                        Fj_to_erase.push_back({i, i1});
                    }
                }
                for(const auto &fac : Fj_to_erase) {
                    F[j].erase(fac);
                }
                update_c_star(c_star, l, F, j);
            }
        }

        if(end) {
            for(int i = 0; i < num_facility; ++i) {
                for(int i1 = 0; i1 < num_colocated_facilities[i]; ++i1) {
                    if(y[{i, i1}].get(GRB_DoubleAttr_X) > EPS) {
                        facilities_to_open.insert(i);
                        break;
                    }
                }
            }
            break;
        }
    }

    std::cout << "open facilities:";
    for(auto i : facilities_to_open) {
        std::cout << ' ' << i;
    }
    std::cout << '\n';
    std::cout << "num facilities opened: " << facilities_to_open.size()
              << " (k=" << k << ", violation=" << (int)facilities_to_open.size() - k << ")\n";

    double total_cost = 0.0;
    std::vector<std::vector<std::pair<double, int>>> color_to_cost_client(num_color);
    for(int j = 0; j < num_client; ++j) {
        double mn_cost = DBL_MAX;
        int assigned_fac = -1;
        for(const auto i : facilities_to_open) {
            double c = dist_p(clients[j].coord, facilities[i].coord, dim, p);
            if(c < mn_cost) {
                mn_cost = c;
                assigned_fac = i;
            }
        }
        color_to_cost_client[clients[j].color].push_back({mn_cost, j});
    }

    std::vector<bool> is_connected(num_client, false);
    std::vector<int> client_assignment(num_client, -1);

    for(int a = 0; a < num_color; ++a) {
        assert((int)color_to_cost_client[a].size() >= colors[a].m && "Not enough clients of each color. This is likely a bug.");
        sort(color_to_cost_client[a].begin(), color_to_cost_client[a].end());
        for(int idx = 0; idx < colors[a].m; ++idx) {
            int j = color_to_cost_client[a][idx].second;
            double cost = color_to_cost_client[a][idx].first;
            is_connected[j] = true;
            total_cost += cost;

            // Find assigned facility
            for(const auto i : facilities_to_open) {
                if(double_eq(dist_p(clients[j].coord, facilities[i].coord, dim, p), cost)) {
                    client_assignment[j] = i;
                    break;
                }
            }
        }
    }

    std::cout << "Total cost of connecting clients: " << total_cost << '\n';

    std::cout << "\nClient assignments (client_id -> facility_id, or OUTLIER):\n";
    int num_outliers = 0;
    for(int j = 0; j < num_client; ++j) {
        if(is_connected[j]) {
            std::cout << "client " << j << " (color " << clients[j].color << ") -> facility " << client_assignment[j] << '\n';
        } else {
            std::cout << "client " << j << " (color " << clients[j].color << ") -> OUTLIER\n";
            num_outliers++;
        }
    }

    std::cout << "\nOutlier summary:\n";
    std::cout << "Total outliers: " << num_outliers << '\n';
    std::vector<int> outliers_per_color(num_color, 0);
    for(int j = 0; j < num_client; ++j) {
        if(!is_connected[j]) {
            outliers_per_color[clients[j].color]++;
        }
    }
    for(int a = 0; a < num_color; ++a) {
        std::cout << "  color " << a << ": " << outliers_per_color[a]
                  << " outliers (of " << (int)color_to_clients[a].size()
                  << " total, connected " << colors[a].m << ")\n";
    }

    return 0;
}