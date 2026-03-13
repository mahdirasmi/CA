#ifndef SOLVER_H
#define SOLVER_H

#include "Grid.h"
#include "Property.h"
#include "Cylinder.h"
#include "Vectors.h"
#include <vector>

class Solver {

private:
    Grid&     Domain_grid;
    Property& fluid_property;
    Vectors&  field_vectors;
    Cylinder& Square_cylinder;

public:
    double flowtime  = 0.0, initialdt;
    int    MaxIter   = 300;
    double Max_error = 1e-6;
    double dtsum     = 0;
    double total_error = 0.0;
    double report_error = 0;
    double omega     = 0.8;
    double Cdf = 0.0, Cdp = 0.0, Cd = 0.0;
    double Cl  = 0.0;
    double CFD_conv = 0.15;
    double CFL_diff = 0.2;
    double Time_period = 0.0;
    double Tavg_stored = 0.0;
    int step_count = 0;   // time elapsed since averaging started (t>=30)
    int TP = 0;
    std::vector<double> CL_history;
    std::vector<double> Time_history;

    Solver(Grid& grid, Property& fuidprop, Vectors& vec_vec, Cylinder& cyl);

    double getinitialdt() const;

    void   Boundary_condition(double dtt);
    void   Interrior_Velocity(double timestep);
    void   pressure_boundary();
    void   Guessiedel(double dtt);
    void   correction_velocity(double dtt);
    void   solve(double ultimate_time);

    double Drag_pressure();
    double Drag_friction();
    double Lift_coefficient();
    void   FFT(const std::vector<double>& signal, std::vector<double>& magnitude);
    double compute_strouhal();
    double RMS(const std::vector<double>& signal);
    void   generate_report();
    double pressure_face(int i, int j);
    void   Monior(double t, double dt);
    void   export_paraview(double flowtime);
};

#endif
