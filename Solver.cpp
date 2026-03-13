#include "Solver.h"
#include "Vectors.h"
#include "Cylinder.h"
#include "Property.h"
#include "Grid.h"
#include <cmath>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <sstream>

using namespace std;

Solver::Solver(Grid& grid, Property& fuidprop, Vectors& vec_vec, Cylinder& cyl)
    : Domain_grid(grid), fluid_property(fuidprop),
      field_vectors(vec_vec), Square_cylinder(cyl), initialdt(0.1) {}

double Solver::getinitialdt() const { return initialdt; }

// ============================================================
//  BOUNDARY CONDITIONS
// ============================================================
void Solver::Boundary_condition(double dtt)
{
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    double dt=dtt, Un=fluid_property.getinlet_average();

    // Top/bottom: symmetry for u (du/dn=0)
    for (int i=0;i<=Nx;++i) {
        field_vectors.u[0   ][i]=field_vectors.u[1   ][i];
        field_vectors.u[Ny-1][i]=field_vectors.u[Ny-2][i];
    }
    // Inlet u=Un; outlet u: convective BC
    for (int j=0;j<Ny;++j) {
        field_vectors.u[j][0]=Un;
        double dx_out=Domain_grid.dx(Nx-1);
        field_vectors.u_next[j][Nx]=field_vectors.u[j][Nx]
            -(field_vectors.u[j][Nx]-field_vectors.u[j][Nx-1])*(Un*dt/dx_out);
    }
    // Inlet v=0; outlet v: convective BC (correct dx_avg)
    for (int j=0;j<=Ny;++j) {
        field_vectors.v[j][0]=0.0;
        double dx_avg=0.5*(Domain_grid.dx(Nx-2)+Domain_grid.dx(Nx-1));
        field_vectors.v_next[j][Nx-1]=field_vectors.v[j][Nx-1]
            -(field_vectors.v[j][Nx-1]-field_vectors.v[j][Nx-2])*(Un*dt/dx_avg);
    }
    // Top/bottom: symmetry for v
    for (int i=0;i<Nx;++i) {
        field_vectors.v[0 ][i]=field_vectors.v[1   ][i];
        field_vectors.v[Ny][i]=field_vectors.v[Ny-1][i];
    }
    // Cylinder no-slip: use face-specific masking functions
    for (int j=1;j<Ny-1;++j)
        for (int i=1;i<Nx;++i)
            if (Square_cylinder.is_insideU(0,0,j,i)) field_vectors.u[j][i]=0.0;
    for (int j=1;j<Ny;++j)
        for (int i=1;i<Nx-1;++i)
            if (Square_cylinder.is_insideV(0,0,j,i)) field_vectors.v[j][i]=0.0;
}

// ============================================================
//  INTERIOR VELOCITY PREDICTOR  (Adams-Bashforth 2nd order)
//  Uses Forward Euler on the very first timestep (step_count==1)
//  to avoid the cold-start amplification problem.
// ============================================================
void Solver::Interrior_Velocity(double timestep)
{
    double dt=timestep;
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    double rho=fluid_property.getrho(), mu=fluid_property.getviscosity();
    // First step: AB weight = (1.5, -0.5), but u_old = u_initial → Ru_x1 ≈ 0
    // so effectively AB collapses to FE on step 1 anyway.
    // We still use the AB formula uniformly — it is safe here because
    // u_old is initialised to the same uniform flow as u (Ru1=0).
    double ab1=1.5, ab2=-0.5;
    if (step_count==1) { ab1=1.0; ab2=0.0; }  // pure Forward Euler on step 1

    // ===== u predictor =====
    for (int j=1;j<Ny-1;++j) {
        for (int i=1;i<Nx;++i) {
            if (Square_cylinder.is_insideU(0,0,j,i)) {
                field_vectors.uupp[j][i]=0.0; field_vectors.u[j][i]=0.0; continue;
            }
            // Cross velocities vn/vs: zero if either contributing v-face is solid
            double vn=(Square_cylinder.is_insideV(0,0,j+1,i-1)||Square_cylinder.is_insideV(0,0,j+1,i))?0.0
                     :0.5*(field_vectors.v[j+1][i-1]+field_vectors.v[j+1][i]);
            double vs=(Square_cylinder.is_insideV(0,0,j,  i-1)||Square_cylinder.is_insideV(0,0,j,  i))?0.0
                     :0.5*(field_vectors.v[j][  i-1]+field_vectors.v[j][  i]);
            // Same-direction neighbours: zero if solid face
            double ue=Square_cylinder.is_insideU(0,0,j,i+1)?0.0:0.5*(field_vectors.u[j][i+1]+field_vectors.u[j][i]);
            double uw=Square_cylinder.is_insideU(0,0,j,i-1)?0.0:0.5*(field_vectors.u[j][i-1]+field_vectors.u[j][i]);
            double un=Square_cylinder.is_insideU(0,0,j+1,i)?0.0:0.5*(field_vectors.u[j+1][i]+field_vectors.u[j][i]);
            double us=Square_cylinder.is_insideU(0,0,j-1,i)?0.0:0.5*(field_vectors.u[j-1][i]+field_vectors.u[j][i]);
            double Ae=Domain_grid.dy(j),Aw=Ae;
            double An=0.5*(Domain_grid.dx(i-1)+Domain_grid.dx(i)),As=An;
            double me=rho*ue*Ae,mw=rho*uw*Aw,mn=rho*vn*An,ms=rho*vs*As;
            double UN=field_vectors.u[j+1][i],US=field_vectors.u[j-1][i];
            double UE=field_vectors.u[j][i+1],UW=field_vectors.u[j][i-1],UP=field_vectors.u[j][i];
            double dpe=Domain_grid.dx(i),dpw=Domain_grid.dx(i-1);
            double dpn=0.5*(Domain_grid.dy(j)+Domain_grid.dy(j+1));
            double dps=0.5*(Domain_grid.dy(j)+Domain_grid.dy(j-1));
            double dfe=mu*(UE-UP)*Ae/dpe,dfw=mu*(UP-UW)*Aw/dpw;
            double dfn=mu*(UN-UP)*An/dpn,dfs=mu*(UP-US)*As/dps;
            double Rux=-(me*ue-mw*uw+mn*un-ms*us)+(dfe-dfw+dfn-dfs);
            // n-1 level
            double vn1=(Square_cylinder.is_insideV(0,0,j+1,i-1)||Square_cylinder.is_insideV(0,0,j+1,i))?0.0
                      :0.5*(field_vectors.v_old[j+1][i-1]+field_vectors.v_old[j+1][i]);
            double vs1=(Square_cylinder.is_insideV(0,0,j,  i-1)||Square_cylinder.is_insideV(0,0,j,  i))?0.0
                      :0.5*(field_vectors.v_old[j][  i-1]+field_vectors.v_old[j][  i]);
            double ue1=Square_cylinder.is_insideU(0,0,j,i+1)?0.0:0.5*(field_vectors.u_old[j][i+1]+field_vectors.u_old[j][i]);
            double uw1=Square_cylinder.is_insideU(0,0,j,i-1)?0.0:0.5*(field_vectors.u_old[j][i-1]+field_vectors.u_old[j][i]);
            double un1=Square_cylinder.is_insideU(0,0,j+1,i)?0.0:0.5*(field_vectors.u_old[j+1][i]+field_vectors.u_old[j][i]);
            double us1=Square_cylinder.is_insideU(0,0,j-1,i)?0.0:0.5*(field_vectors.u_old[j-1][i]+field_vectors.u_old[j][i]);
            double me1=rho*ue1*Ae,mw1=rho*uw1*Aw,mn1=rho*vn1*An,ms1=rho*vs1*As;
            double UN1=field_vectors.u_old[j+1][i],US1=field_vectors.u_old[j-1][i];
            double UE1=field_vectors.u_old[j][i+1],UW1=field_vectors.u_old[j][i-1],UP1=field_vectors.u_old[j][i];
            double de1=mu*(UE1-UP1)*Ae/dpe,dw1=mu*(UP1-UW1)*Aw/dpw;
            double dn1=mu*(UN1-UP1)*An/dpn,ds1=mu*(UP1-US1)*As/dps;
            double Rux1=-(me1*ue1-mw1*uw1+mn1*un1-ms1*us1)+(de1-dw1+dn1-ds1);
            double gamma=An*Domain_grid.dy(j);
            field_vectors.uupp[j][i]=UP+(dt/(rho*gamma))*(ab1*Rux+ab2*Rux1);
        }
    }

    // ===== v predictor =====
    for (int j=1;j<Ny;++j) {
        for (int i=1;i<Nx-1;++i) {
            if (Square_cylinder.is_insideV(0,0,j,i)) {
                field_vectors.vvpp[j][i]=0.0; field_vectors.v[j][i]=0.0; continue;
            }
            double ue=(Square_cylinder.is_insideU(0,0,j,  i+1)||Square_cylinder.is_insideU(0,0,j-1,i+1))?0.0
                     :0.5*(field_vectors.u[j][i+1]+field_vectors.u[j-1][i+1]);
            double uw=(Square_cylinder.is_insideU(0,0,j,  i  )||Square_cylinder.is_insideU(0,0,j-1,i  ))?0.0
                     :0.5*(field_vectors.u[j][i  ]+field_vectors.u[j-1][i  ]);
            double vn=Square_cylinder.is_insideV(0,0,j+1,i)?0.0:0.5*(field_vectors.v[j+1][i]+field_vectors.v[j][i]);
            double vs=Square_cylinder.is_insideV(0,0,j-1,i)?0.0:0.5*(field_vectors.v[j-1][i]+field_vectors.v[j][i]);
            double ve=Square_cylinder.is_insideV(0,0,j,i+1)?0.0:0.5*(field_vectors.v[j][i+1]+field_vectors.v[j][i]);
            double vw=Square_cylinder.is_insideV(0,0,j,i-1)?0.0:0.5*(field_vectors.v[j][i-1]+field_vectors.v[j][i]);
            double Ae=0.5*(Domain_grid.dy(j)+Domain_grid.dy(j-1)),Aw=Ae;
            double An=Domain_grid.dx(i),As=An;
            double me=rho*ue*Ae,mw=rho*uw*Aw,mn=rho*vn*An,ms=rho*vs*As;
            double VN=field_vectors.v[j+1][i],VS=field_vectors.v[j-1][i];
            double VE=field_vectors.v[j][i+1],VW=field_vectors.v[j][i-1],VP=field_vectors.v[j][i];
            double dpe=0.5*(Domain_grid.dx(i)+Domain_grid.dx(i+1));
            double dpw=0.5*(Domain_grid.dx(i)+Domain_grid.dx(i-1));
            double dpn=Domain_grid.dy(j),dps=Domain_grid.dy(j-1);
            double dfe=mu*(VE-VP)*Ae/dpe,dfw=mu*(VP-VW)*Aw/dpw;
            double dfn=mu*(VN-VP)*An/dpn,dfs=mu*(VP-VS)*As/dps;
            double Ruy=-(me*ve-mw*vw+mn*vn-ms*vs)+(dfe-dfw+dfn-dfs);
            // n-1
            double ue1=(Square_cylinder.is_insideU(0,0,j,  i+1)||Square_cylinder.is_insideU(0,0,j-1,i+1))?0.0
                      :0.5*(field_vectors.u_old[j][i+1]+field_vectors.u_old[j-1][i+1]);
            double uw1=(Square_cylinder.is_insideU(0,0,j,  i  )||Square_cylinder.is_insideU(0,0,j-1,i  ))?0.0
                      :0.5*(field_vectors.u_old[j][i  ]+field_vectors.u_old[j-1][i  ]);
            double vn1=Square_cylinder.is_insideV(0,0,j+1,i)?0.0:0.5*(field_vectors.v_old[j+1][i]+field_vectors.v_old[j][i]);
            double vs1=Square_cylinder.is_insideV(0,0,j-1,i)?0.0:0.5*(field_vectors.v_old[j-1][i]+field_vectors.v_old[j][i]);
            double ve1=Square_cylinder.is_insideV(0,0,j,i+1)?0.0:0.5*(field_vectors.v_old[j][i+1]+field_vectors.v_old[j][i]);
            double vw1=Square_cylinder.is_insideV(0,0,j,i-1)?0.0:0.5*(field_vectors.v_old[j][i-1]+field_vectors.v_old[j][i]);
            double me1=rho*ue1*Ae,mw1=rho*uw1*Aw,mn1=rho*vn1*An,ms1=rho*vs1*As;
            double VN1=field_vectors.v_old[j+1][i],VS1=field_vectors.v_old[j-1][i];
            double VE1=field_vectors.v_old[j][i+1],VW1=field_vectors.v_old[j][i-1],VP1=field_vectors.v_old[j][i];
            double de1=mu*(VE1-VP1)*Ae/dpe,dw1=mu*(VP1-VW1)*Aw/dpw;
            double dn1=mu*(VN1-VP1)*An/dpn,ds1=mu*(VP1-VS1)*As/dps;
            double Ruy1=-(me1*ve1-mw1*vw1+mn1*vn1-ms1*vs1)+(de1-dw1+dn1-ds1);
            double gamma=Domain_grid.dx(i)*Ae;
            field_vectors.vvpp[j][i]=VP+(dt/(rho*gamma))*(ab1*Ruy+ab2*Ruy1);
        }
    }
}

// ============================================================
//  GAUSS-SEIDEL PRESSURE POISSON
//  The Neumann BC at cylinder walls is enforced by ghost-cell approach:
//  solid cells neighbouring a wall-adjacent fluid cell are set equal to
//  that fluid cell's pressure inside every GS iteration.
//  This replaces the separate pressure_boundary() pre-call which was
//  setting the wrong cells and was overwritten by GS anyway.
// ============================================================
void Solver::Guessiedel(double dtt)
{
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    double rho=fluid_property.getrho(), dt=dtt;

    for (int iter=0;iter<MaxIter;++iter) {
        double maxerr=0.0;

        // --- Ghost-cell Neumann BC: set solid neighbour = fluid cell pressure ---
        // This must happen at the START of each iteration so GS reads correct ghosts.
        // get_faces identifies fluid cells; we update the SOLID cell on the other side.
        for (int j=1;j<Ny-1;++j) {
            for (int i=1;i<Nx-1;++i) {
                bool lf=false,rf=false,bf=false,tf=false;
                Square_cylinder.get_faces(0,0,lf,rf,bf,tf,j,i);
                if (!(lf||rf||bf||tf)) continue;
                // lf: fluid cell i=9, solid cell i+1=10  → P_solid = P_fluid
                if (lf) field_vectors.P_next[j][i+1] = field_vectors.P_next[j][i];
                // rf: fluid cell i=30, solid cell i-1=29 → P_solid = P_fluid
                if (rf) field_vectors.P_next[j][i-1] = field_vectors.P_next[j][i];
                // bf: fluid cell j=9, solid cell j+1=10  → P_solid = P_fluid
                if (bf) field_vectors.P_next[j+1][i] = field_vectors.P_next[j][i];
                // tf: fluid cell j=30, solid cell j-1=29 → P_solid = P_fluid
                if (tf) field_vectors.P_next[j-1][i] = field_vectors.P_next[j][i];
            }
        }

        // --- Gauss-Seidel sweep over fluid cells ---
        for (int j=1;j<Ny-1;++j) {
            for (int i=1;i<Nx-1;++i) {
                if (Square_cylinder.is_inside(0,0,j,i)) continue;
                double Ae=Domain_grid.dy(j),Aw=Ae,An=Domain_grid.dx(i),As=An;
                double dpe=0.5*(Domain_grid.dx(i)+Domain_grid.dx(i+1));
                double dpw=0.5*(Domain_grid.dx(i)+Domain_grid.dx(i-1));
                double dpn=0.5*(Domain_grid.dy(j)+Domain_grid.dy(j+1));
                double dps=0.5*(Domain_grid.dy(j)+Domain_grid.dy(j-1));
                double aE=Ae/dpe,aW=Aw/dpw,aN=An/dpn,aS=As/dps,ap=aE+aW+aN+aS;
                double pN=field_vectors.P_next[j+1][i],pS=field_vectors.P_next[j-1][i];
                double pE=field_vectors.P_next[j][i+1],pW=field_vectors.P_next[j][i-1];
                double upE=field_vectors.uupp[j][i+1],upW=field_vectors.uupp[j][i];
                double vpN=field_vectors.vvpp[j+1][i],vpS=field_vectors.vvpp[j][i];
                double bp=-(rho/dt)*((upE-upW)*Ae+(vpN-vpS)*An);
                double PP=(aN*pN+aS*pS+aE*pE+aW*pW+bp)/ap;
                double newP=field_vectors.P[j][i]*(1.0-omega)+omega*PP;
                maxerr=max(maxerr,fabs(newP-field_vectors.P_next[j][i]));
                field_vectors.P_next[j][i]=newP;
            }
        }

        // Domain boundary pressures
        for (int i=0;i<Nx;++i) {
            field_vectors.P_next[0   ][i]=field_vectors.P_next[1   ][i];
            field_vectors.P_next[Ny-1][i]=field_vectors.P_next[Ny-2][i];
        }
        for (int j=0;j<Ny;++j) {
            field_vectors.P_next[j][0   ]=field_vectors.P_next[j][1];
            field_vectors.P_next[j][Nx-1]=0.0;
        }

        field_vectors.P=field_vectors.P_next;
        report_error=maxerr;
        if (maxerr<Max_error) break;
    }
}

// pressure_boundary is now a no-op (logic moved into Guessiedel)
void Solver::pressure_boundary() {}

// ============================================================
//  VELOCITY CORRECTION
// ============================================================
void Solver::correction_velocity(double dtt)
{
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    double rho=fluid_property.getrho(), dt=dtt;
    for (int j=1;j<Ny-1;++j) {
        for (int i=1;i<Nx;++i) {
            if (Square_cylinder.is_insideU(0,0,j,i)) { field_vectors.u_next[j][i]=0.0; continue; }
            double da=0.5*(Domain_grid.dx(i)+Domain_grid.dx(i-1));
            field_vectors.u_next[j][i]=field_vectors.uupp[j][i]
                -dt*(field_vectors.P_next[j][i]-field_vectors.P_next[j][i-1])/(rho*da);
        }
    }
    for (int j=1;j<Ny;++j) {
        for (int i=1;i<Nx-1;++i) {
            if (Square_cylinder.is_insideV(0,0,j,i)) { field_vectors.v_next[j][i]=0.0; continue; }
            double da=0.5*(Domain_grid.dy(j)+Domain_grid.dy(j-1));
            field_vectors.v_next[j][i]=field_vectors.vvpp[j][i]
                -dt*(field_vectors.P_next[j][i]-field_vectors.P_next[j-1][i])/(rho*da);
        }
    }
}

// ============================================================
//  FORCE COEFFICIENTS
// ============================================================
double Solver::Drag_pressure()
{
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    double rho=fluid_property.getrho(),Uin=fluid_property.getinlet_average(),D=Domain_grid.getD();
    double Fx=0.0;
    for (int j=1;j<Ny-1;++j)
        for (int i=1;i<Nx-1;++i) {
            bool lf=false,rf=false,bf=false,tf=false;
            Square_cylinder.get_faces(0,0,lf,rf,bf,tf,j,i);
            if (!(lf||rf||bf||tf)) continue;
            if (lf) Fx+=field_vectors.P[j][i]*Domain_grid.dy(j);
            if (rf) Fx-=field_vectors.P[j][i]*Domain_grid.dy(j);
        }
    return Cdp=2.0*Fx/(rho*Uin*Uin*D);
}

double Solver::Drag_friction()
{
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    double rho=fluid_property.getrho(),mu=fluid_property.getviscosity();
    double Uin=fluid_property.getinlet_average(),D=Domain_grid.getD();
    double Fx=0.0;
    for (int j=1;j<Ny-1;++j)
        for (int i=1;i<Nx-1;++i) {
            bool lf=false,rf=false,bf=false,tf=false;
            Square_cylinder.get_faces(0,0,lf,rf,bf,tf,j,i);
            if (!(lf||rf||bf||tf)) continue;
            // Bottom/top faces: friction drag from u shear
            if (bf) {
                double dy_half=0.5*Domain_grid.dy(j),dS=Domain_grid.dx(i);
                double uc=0.5*(field_vectors.u[j][i]+field_vectors.u[j][i+1]);
                Fx+=mu*(uc/dy_half)*dS;
            }
            if (tf) {
                double dy_half=0.5*Domain_grid.dy(j),dS=Domain_grid.dx(i);
                double uc=0.5*(field_vectors.u[j][i]+field_vectors.u[j][i+1]);
                Fx+=mu*(uc/dy_half)*dS;
            }
        }
    return Cdf=2.0*Fx/(rho*Uin*Uin*D);
}

double Solver::Lift_coefficient()
{
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    double rho=fluid_property.getrho(),Uin=fluid_property.getinlet_average(),D=Domain_grid.getD();
    double Fy=0.0;
    for (int j=1;j<Ny-1;++j)
        for (int i=1;i<Nx-1;++i) {
            bool lf=false,rf=false,bf=false,tf=false;
            Square_cylinder.get_faces(0,0,lf,rf,bf,tf,j,i);
            if (!(lf||rf||bf||tf)) continue;
            if (bf) Fy+=field_vectors.P[j][i]*Domain_grid.dx(i);
            if (tf) Fy-=field_vectors.P[j][i]*Domain_grid.dx(i);
        }
    return Cl=2.0*Fy/(rho*Uin*Uin*D);
}

// ============================================================
//  STROUHAL NUMBER  (zero-crossing of CL with time weighting)
//  Counts upward zero-crossings in CL_history to get shedding frequency.
// ============================================================
double Solver::compute_strouhal()
{
    if (CL_history.size()<4 || Time_history.size()<4) return 0.0;
    // Count upward zero crossings
    int crossings=0;
    double t_first=-1, t_last=-1;
    for (int k=1;k<(int)CL_history.size();++k) {
        if (CL_history[k-1]<0.0 && CL_history[k]>=0.0) {
            ++crossings;
            if (t_first<0) t_first=Time_history[k];
            t_last=Time_history[k];
        }
    }
    if (crossings<2) return 0.0;
    double T=2.0*(t_last-t_first)/(crossings-1);  // average period
    double St=(Domain_grid.getD()/fluid_property.getinlet_average())/T;
    return St;
}

// ============================================================
//  MAIN SOLVER LOOP
// ============================================================
void Solver::solve(double ultimate_time)
{
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    double rho=fluid_property.getrho(), mu=fluid_property.getviscosity();
    double Un=fluid_property.getinlet_average(), dt=initialdt;
    double sCdp=0,sCdf=0,sCl=0,Tavg=0;

    // Asymmetric perturbation: half-period sine breaks symmetry → triggers shedding
    for (int j=1;j<Ny;++j)
        for (int i=1;i<Nx-1;++i) {
            if (Square_cylinder.is_insideV(0,0,j,i)) continue;
            double yv=Domain_grid.getY(j);
            if (yv>=9.5&&yv<=10.5)
                field_vectors.v[j][i]+=0.01*Un*sin(M_PI*(yv-9.5));
        }

    while (flowtime<ultimate_time) {
        field_vectors.u_old=field_vectors.u;
        field_vectors.v_old=field_vectors.v;

        Boundary_condition(dt);
        field_vectors.uupp=field_vectors.u;
        field_vectors.vvpp=field_vectors.v;
        Interrior_Velocity(dt);
        pressure_boundary();   // no-op; Neumann BC is inside Guessiedel
        Guessiedel(dt);
        correction_velocity(dt);

        // Re-apply outlet u BC after correction (i=Nx face not in correction loop)
        for (int j=0;j<Ny;++j) {
            double dx_out=Domain_grid.dx(Nx-1);
            field_vectors.u_next[j][Nx]=field_vectors.u[j][Nx]
                -(field_vectors.u[j][Nx]-field_vectors.u[j][Nx-1])*(Un*dt/dx_out);
        }

        field_vectors.u=field_vectors.u_next;
        field_vectors.v=field_vectors.v_next;
        ++step_count;

        // Time averaging and force recording (after transient t>=30)
        if (flowtime>=30.0) {
            for (int j=0;j<Ny;++j)
                for (int i=0;i<=Nx;++i)
                    field_vectors.sumu[j][i]+=field_vectors.u[j][i]*dt;
            double cdp=Drag_pressure(), cdf=Drag_friction(), cl=Lift_coefficient();
            Cd=cdp+cdf;
            sCdp+=cdp*dt; sCdf+=cdf*dt; sCl+=cl*dt; Tavg+=dt;
            Tavg_stored=Tavg;
            CL_history.push_back(cl);
            Time_history.push_back(flowtime);   // needed for Strouhal
            cout<<" Avg Cdp="<<sCdp/Tavg<<"  Cdf="<<sCdf/Tavg
                <<"  Cd="<<(sCdp+sCdf)/Tavg<<"  Cl="<<sCl/Tavg<<endl;
        } else {
            Drag_pressure(); Drag_friction(); Lift_coefficient(); Cd=Cdp+Cdf;
            cout<<" Inst Cdp="<<Cdp<<"  Cdf="<<Cdf<<"  Cd="<<Cd<<"  Cl="<<Cl<<endl;
        }

        // Adaptive dt (CFL)
        double mindt=initialdt,Mv=0.0;
        for (int j=1;j<Ny;++j)
            for (int i=1;i<Nx-1;++i) {
                double uv=0.5*(field_vectors.u[j][i]+field_vectors.u[j][i+1]);
                double vv=0.5*(field_vectors.v[j][i]+field_vectors.v[j+1][i]);
                double V=sqrt(uv*uv+vv*vv); Mv=max(Mv,V);
                if (V>1e-4) {
                    double dxm=min(Domain_grid.dx(i),Domain_grid.dy(j));
                    mindt=min(mindt,min(CFD_conv*dxm/V, CFL_diff*dxm/(mu/rho)));
                }
            }
        dt=(Mv>1e-4)?mindt:initialdt;

        Monior(flowtime,dt);
        if (flowtime>130.0) export_paraview(flowtime);
        flowtime+=dt;
    }
}

// ============================================================
//  GENERATE REPORT
// ============================================================
void Solver::generate_report()
{
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    ofstream CV("Contour_V.txt"),Cu("Contour_u.txt"),Cv("Contour_v.txt"),CP("Contour_P.txt");
    ofstream R2("Recirculation2.txt"),Rm("Recirculation_mean.txt");
    for (int j=0;j<Ny;++j) {
        for (int i=0;i<Nx;++i) {
            double xp=Domain_grid.getX(i)+0.5*Domain_grid.dx(i);
            double yp=Domain_grid.getY(j)+0.5*Domain_grid.dy(j);
            double ua=0.5*(field_vectors.u[j][i]+field_vectors.u[j][i+1]);
            double va=0.5*(field_vectors.v[j][i]+field_vectors.v[j+1][i]);
            CV<<xp<<"\t"<<yp<<"\t"<<sqrt(ua*ua+va*va)<<"\n";
            Cu<<xp<<"\t"<<yp<<"\t"<<ua<<"\n";
            Cv<<xp<<"\t"<<yp<<"\t"<<va<<"\n";
            CP<<xp<<"\t"<<yp<<"\t"<<field_vectors.P[j][i]<<"\n";
        }
        double xw=Domain_grid.getX(Nx),yp=Domain_grid.getY(j)+0.5*Domain_grid.dy(j);
        double uw=field_vectors.u[j][Nx],vw=0.5*(field_vectors.v[j][Nx-1]+field_vectors.v[j+1][Nx-1]);
        CV<<xw<<"\t"<<yp<<"\t"<<sqrt(uw*uw+vw*vw)<<"\n";
        Cu<<xw<<"\t"<<yp<<"\t"<<uw<<"\n";
        Cv<<xw<<"\t"<<yp<<"\t"<<vw<<"\n";
        CP<<xw<<"\t"<<yp<<"\t"<<field_vectors.P[j][Nx-1]<<"\n";
        CV<<"\n";Cu<<"\n";Cv<<"\n";CP<<"\n";
    }
    // Centreline row (closest to y=10)
    int jj=0; double md=1e9;
    for (int j=0;j<Ny;++j) {
        double yc=Domain_grid.getY(j)+0.5*Domain_grid.dy(j);
        if (fabs(yc-10.0)<md){md=fabs(yc-10.0);jj=j;}
    }
    // Divide by Tavg_stored (time since t=30), NOT total flowtime
    double tavg=(Tavg_stored>0.0)?Tavg_stored:flowtime;
    for (int i=0;i<=Nx;++i) {
        double x=Domain_grid.getX(i);
        R2<<x<<" "<<field_vectors.u[jj][i]<<"\n";
        Rm<<x<<" "<<field_vectors.sumu[jj][i]/tavg<<"\n";
    }
    CV.close();Cu.close();Cv.close();CP.close();R2.close();Rm.close();
    cout<<"Contour data saved\n";
}

// ============================================================
//  MONITOR & PARAVIEW
// ============================================================
void Solver::Monior(double ft,double dt)
{
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    cout<<"time="<<setw(8)<<ft<<"  dt="<<dt
        <<"  u="<<field_vectors.u[Ny/2][Nx/2]<<"  err="<<report_error<<endl;
    ofstream ff("Forces.txt",ios::app);
    ff<<setw(12)<<ft<<setw(15)<<Cdp<<setw(15)<<Cdf<<setw(15)<<Cl<<"\n";
    ff.close();
}

void Solver::export_paraview(double ft)
{
    static int ls=-1; int cur=static_cast<int>(ft);
    if (cur<=ls) return; ls=cur;
    int Nx=Domain_grid.getNx(), Ny=Domain_grid.getNy();
    ostringstream fn; fn<<"flow_"<<cur<<".vts";
    ofstream vtk(fn.str());
    if (!vtk.is_open()) { cerr<<"Cannot open ParaView file\n"; return; }
    vtk<<"<?xml version=\"1.0\"?>\n<VTKFile type=\"StructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
       <<"<StructuredGrid WholeExtent=\"0 "<<Nx<<" 0 "<<Ny<<" 0 0\">\n"
       <<"<Piece Extent=\"0 "<<Nx<<" 0 "<<Ny<<" 0 0\">\n<Points>\n"
       <<"<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (int j=0;j<=Ny;++j)
        for (int i=0;i<=Nx;++i)
            vtk<<Domain_grid.getX(i)<<" "<<Domain_grid.getY(j)<<" 0.0\n";
    vtk<<"</DataArray>\n</Points>\n<CellData Scalars=\"Pressure\">\n"
       <<"<DataArray type=\"Float64\" Name=\"Pressure\" format=\"ascii\">\n";
    for (int j=0;j<Ny;++j) for (int i=0;i<Nx;++i) vtk<<field_vectors.P[j][i]<<"\n";
    vtk<<"</DataArray>\n<DataArray type=\"Float64\" Name=\"VelocityMagnitude\" format=\"ascii\">\n";
    for (int j=0;j<Ny;++j) for (int i=0;i<Nx;++i) {
        double ua=0.5*(field_vectors.u[j][i]+field_vectors.u[j][i+1]);
        double va=0.5*(field_vectors.v[j][i]+field_vectors.v[j+1][i]);
        vtk<<sqrt(ua*ua+va*va)<<"\n";
    }
    vtk<<"</DataArray>\n</CellData>\n</Piece>\n</StructuredGrid>\n</VTKFile>\n";
    vtk.close(); cout<<"ParaView: "<<fn.str()<<"\n";
}

double Solver::RMS(const vector<double>& s) {
    if (s.empty()) return 0.0;
    double m=0; for (auto v:s) m+=v; m/=s.size();
    double r=0; for (auto v:s) r+=(v-m)*(v-m);
    return sqrt(r/s.size());
}
void Solver::FFT(const vector<double>&,vector<double>&) {}
double Solver::pressure_face(int,int) { return 0.0; }
