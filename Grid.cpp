#include "Grid.h"
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <stdexcept>

using namespace std;


Grid::Grid(int Nx1, int Nx2, int Nx3,
           int Ny1, int Ny2, int Ny3,
           double Ld, double Hd,double FC)
    : Nx{Nx1, Nx2, Nx3},
      Ny{Ny1, Ny2, Ny3},
      L(Ld), H(Hd),
      dxx(Nx1 + Nx2 + Nx3),
      dyy(Ny1 + Ny2 + Ny3),
      x_c(Nx1 + Nx2 + Nx3 + 1, 0.0),
      y_c(Ny1 + Ny2 + Ny3 + 1, 0.0),
      dl{0.326923 * L, 0.0384615 * L, 0.63461538 * L}, // length of each block
      dH{0.475 * H, 0.05 * H, 0.475 * H}, First_cell_size(FC)
{
    Middle_block_size();

    int totan_nx = Nx[0] + Nx[1] + Nx[2];
    int totan_ny = Ny[0] + Ny[1] + Ny[2];

    dxx.resize(totan_nx);
    dyy.resize(totan_ny);       
    x_c.resize(totan_nx + 1);
    y_c.resize(totan_ny + 1);
    compute_dxx();
    compute_dyy();
    build_coordinates();
}

// ===================== MIDDLE BLOCK SIZE ADJUSTMENT =====================
void Grid::Middle_block_size()
{
    double NMx=dl[1]/First_cell_size;
    double NMy=dH[1]/First_cell_size;
    Nx[1]=static_cast<int>(round(NMx));
    Ny[1]=static_cast<int>(round(NMy));

  
    
}

//Growth rate function 
double Grid::solve_r_bisection(double Lseg, double dx1, int N)
{
    

    double lo = 1.0;
    double hi = pow(Lseg / dx1, 1.0 / (N - 1));

    auto f = [&](double r) {
        return dx1 * (pow(r, N) - 1.0) / (r - 1.0) - Lseg;
    };

    for (int k = 0; k < 100; ++k) {
        double mid = 0.5 * (lo + hi);
        if (f(mid) > 0.0)
            hi = mid;
        else
            lo = mid;
    }
    return 0.5 * (lo + hi);
}


// Stretching function
double Grid::stretch(double Lseg, int N, int i, double dx1)
{
    double r = solve_r_bisection(Lseg, dx1, N);
    return dx1 * pow(r, i);
}

// ===================== DX COMPUTATION =====================

void Grid::compute_dxx()
{
    
    Middle_block_size();

    int N0 = Nx[0], N1 = Nx[1], N2 = Nx[2];
    int Ntot = N0 + N1 + N2;

    vector<double> w(Ntot, 0.0);

    double dx1 = First_cell_size; // first cell size
    double ssum=0.0;

    // Block 0 (left, stretched)
    for (int i = 0; i < N0; ++i){

        w[N0 - 1 - i] = stretch(dl[0], N0, i, dx1);
    }
    



    // Block 1 (middle, uniform)
    for (int i = 0; i < N1; ++i)
        w[N0 + i] = w[N0 - 1];

    // Block 2 (right, stretched)
    for (int i = 0; i < N2; ++i){
        w[N0 + N1 + i] = stretch(dl[2], N2, i, dx1);
       }

       

    // Normalize
    double s[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < Ntot; ++i) {
        if (i < N0) s[0] += w[i];
        else if (i < N0 + N1) s[1] += w[i];
        else s[2] += w[i];
    }

    for (int i = 0; i < N0; ++i)
        dxx[i] = dl[0] * w[i] / s[0];
    for (int i = 0; i < N1; ++i)
        dxx[N0 + i] = dl[1] * w[N0 + i] ;
    for (int i = 0; i < N2; ++i)
        dxx[N0 + N1 + i] = dl[2] * w[N0 + N1 + i] / s[2];

      
}

// ===================== DY COMPUTATION =====================



void Grid::compute_dyy()
{
    Middle_block_size();
    int N0y = Ny[0], N1y = Ny[1], N2y = Ny[2];
    int Ntoty = N0y + N1y + N2y;

    vector<double> wy(Ntoty, 0.0);

    double dy1 = First_cell_size;
    double ssumy=0.0;

    for (int j = 0; j < N0y; ++j){
        wy[N0y - 1 - j] = stretch(dH[0], N0y, j, dy1);
         ssumy+=wy[N0y - 1 - j];}

    

    for (int j = 0; j < N1y; ++j)
        wy[N0y + j] = wy[N0y - 1];



    for (int j = 0; j < N2y; ++j)
        wy[N0y + N1y + j] = stretch(dH[2], N2y, j, dy1);

    double s[3] = {0.0, 0.0, 0.0};
    for (int j = 0; j < Ntoty; ++j) {
        if (j < N0y) s[0] += wy[j];
        else if (j < N0y + N1y) s[1] += wy[j];
        else s[2] += wy[j];
    }

    for (int j = 0; j < N0y; ++j)
        dyy[j] = dH[0] * wy[j] / s[0];
    for (int j = 0; j < N1y; ++j)
        dyy[N0y + j] = dH[1] * wy[N0y + j] ;
    for (int j = 0; j < N2y; ++j)
        dyy[N0y + N1y + j] = dH[2] * wy[N0y + N1y + j] / s[2];



         cout<< "Middle block Nx= "<<Nx[1]<< '\t'<<" Middle block Ny= "<<Ny[1]<<endl<<endl;

    
          //  for (int j = 0; j < N1y; ++j)
        //cout<<j<<'\t'<<   dyy[N0y + j]<<'\t'<<ssumy<<endl;
         
}

// ===================== COORDINATES =====================

void Grid::build_coordinates()
{
    for (size_t i = 1; i < x_c.size(); ++i)
        x_c[i] = x_c[i - 1] + dxx[i - 1];

    for (size_t j = 1; j < y_c.size(); ++j)
        y_c[j] = y_c[j - 1] + dyy[j - 1];
}

// ===================== OUTPUT =====================

void Grid::mesh_generation()
{
    ofstream f("Mesh.dat");

    int Nx_total = Nx[0] + Nx[1] + Nx[2];
    int Ny_total = Ny[0] + Ny[1] + Ny[2];

    for (int j = 0; j <= Ny_total; ++j) {
        for (int i = 0; i <= Nx_total; ++i){
         f << x_c[i] << '\t' << y_c[j] << '\n';
        }
        f << '\n';
    }
}



double Grid::getX(int i) const { return x_c[i]; }
double Grid::getY(int j) const { return y_c[j]; }
double Grid::dx(int i) const { return dxx[i]; }
double Grid::dy(int j) const { return dyy[j]; }
int Grid::getNx() const { return int(x_c.size()) - 1; }
int Grid::getNy() const { return int(y_c.size()) - 1; }
double Grid::getD() const { return 1.0; }
