#include "Grid.h"
#include "Property.h"
#include "Cylinder.h"
#include <iostream>
#include <fstream>
#include <cmath>
#include <iomanip>
#include <numeric>

using namespace std;

// Cylinder occupies x in [8.5,9.5], y in [9.5,10.5]
static constexpr double CYL_X0 = 8.5;
static constexpr double CYL_X1 = 9.5;
static constexpr double CYL_Y0 = 9.5;
static constexpr double CYL_Y1 = 10.5;
static constexpr double EPS    = 1e-5;

Cylinder::Cylinder(double xc, double yc, Grid& g, Vectors& v)
    : xsc(xc), ysc(yc), grid(g), D(1), field_vectors(v) {}

// -----------------------------------------------------------------------
// is_inside  — pressure cell masking
// Uses CELL-CENTRE coordinates: xc[i]+dx/2, yc[j]+dy/2
// Strict interior test (open interval) so wall-boundary cells stay fluid.
// -----------------------------------------------------------------------
bool Cylinder::is_inside(double /*xx*/, double /*yy*/, int j, int i) const
{
    double xp = grid.getX(i) + 0.5*grid.dx(i);
    double yp = grid.getY(j) + 0.5*grid.dy(j);
    return (xp > CYL_X0 + EPS && xp < CYL_X1 - EPS &&
            yp > CYL_Y0 + EPS && yp < CYL_Y1 - EPS);
}

// -----------------------------------------------------------------------
// is_insideU — u-face masking
// u[j][i] lives at x = getX(i), y = cell-ROW CENTRE = 0.5*(getY(j)+getY(j+1))
//
// FIX vs Set 1: Set 1 used yc=getY(j) (bottom edge) which falsely zeroed
// row j=30 (first FLUID row above the cylinder top wall):
//   getY(30)=10.5 → 10.5 <= CYL_Y1+EPS → TRUE → u[30][10..30] wrongly zeroed.
// With cell-row centre: 0.5*(10.5+10.55)=10.525 > CYL_Y1+EPS → correctly fluid.
// -----------------------------------------------------------------------
bool Cylinder::is_insideU(double /*xx*/, double /*yy*/, int j, int i) const
{
    double xu     = grid.getX(i);
    double yc_row = 0.5*(grid.getY(j) + grid.getY(j+1));   // cell-ROW CENTRE
    return (xu     >= CYL_X0 - EPS && xu     <= CYL_X1 + EPS &&
            yc_row >= CYL_Y0 - EPS && yc_row <= CYL_Y1 + EPS);
}

// -----------------------------------------------------------------------
// is_insideV — v-face masking
// v[j][i] lives at y = getY(j), x = cell-COLUMN CENTRE = 0.5*(getX(i)+getX(i+1))
// -----------------------------------------------------------------------
bool Cylinder::is_insideV(double /*xx*/, double /*yy*/, int j, int i) const
{
    double xc_col = 0.5*(grid.getX(i) + grid.getX(i+1));   // cell-COLUMN CENTRE
    double yv     = grid.getY(j);
    return (xc_col >= CYL_X0 - EPS && xc_col <= CYL_X1 + EPS &&
            yv     >= CYL_Y0 - EPS && yv     <= CYL_Y1 + EPS);
}

// -----------------------------------------------------------------------
// get_faces — identify FLUID cells adjacent to each cylinder wall face.
//
// Convention (index-based, NOT coordinate-based):
//   lf : fluid cell immediately LEFT  of cylinder  → right edge getX(i+1)==8.5
//   rf : fluid cell immediately RIGHT of cylinder  → left  edge getX(i)  ==9.5
//   bf : fluid cell immediately BELOW cylinder     → top   edge getY(j+1)==9.5
//   tf : fluid cell immediately ABOVE cylinder     → bottom edge getY(j) ==10.5
//
// All four correctly identify FLUID cells (not solid cells).
// Perpendicular span check uses cell edges so no cell is double-counted.
// -----------------------------------------------------------------------
void Cylinder::get_faces(double /*xx*/, double /*yy*/,
                         bool& lf, bool& rf, bool& bf, bool& tf,
                         int j, int i) const
{
    const double eps = 1e-4;
    lf = rf = bf = tf = false;

    // LEFT face: fluid cell whose right edge == 8.5
    if (fabs(grid.getX(i+1) - CYL_X0) < eps &&
        grid.getY(j)   >= CYL_Y0 - eps &&
        grid.getY(j+1) <= CYL_Y1 + eps)
        lf = true;

    // RIGHT face: fluid cell whose left edge == 9.5
    if (fabs(grid.getX(i) - CYL_X1) < eps &&
        grid.getY(j)   >= CYL_Y0 - eps &&
        grid.getY(j+1) <= CYL_Y1 + eps)
        rf = true;

    // BOTTOM face: fluid cell whose top edge == 9.5
    if (fabs(grid.getY(j+1) - CYL_Y0) < eps &&
        grid.getX(i)   >= CYL_X0 - eps &&
        grid.getX(i+1) <= CYL_X1 + eps)
        bf = true;

    // TOP face: fluid cell whose bottom edge == 10.5
    if (fabs(grid.getY(j) - CYL_Y1) < eps &&
        grid.getX(i)   >= CYL_X0 - eps &&
        grid.getX(i+1) <= CYL_X1 + eps)
        tf = true;
}

bool Cylinder::is_inside2(double x, double y, int /*j*/, int /*i*/) const
{
    return (x >= xsc-D/2.0-0.001 && x <= xsc+D/2.0 &&
            y >= ysc-D/2.0-0.001 && y <= ysc+D/2.0);
}
