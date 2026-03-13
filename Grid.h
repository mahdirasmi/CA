#ifndef GRID_H
#define GRID_H

#include <vector>

class Grid {
public:
    Grid(int Nx1, int Nx2, int Nx3,
         int Ny1, int Ny2, int Ny3,
         double Ld, double Hd, double FC); //lENGTH, HEIGHT, FIRST CELL SIZE

    double getX(int i) const;
    double getY(int j) const;
    double dx(int i) const;
    double dy(int j) const;
    int getNx() const;
    int getNy() const;
    double getD() const;

public:
    enum BlockIndex { LEFT = 0, MIDDLE = 1, RIGHT = 2 };

    std::vector<int> Nx, Ny;
    double L, H;

    double First_cell_size;


    std::vector<double> x_c, y_c;
    std::vector<double> dxx, dyy;

    std::vector<double> dl;
    std::vector<double> dH;

    void Middle_block_size();

    double solve_r_bisection(double Lseg, double dx1, int N);

    double stretch(double Lseg, int N, int i, double dx1);
 
    void mesh_generation();

    void compute_dxx();
    void compute_dyy();
    void build_coordinates();
};


#endif