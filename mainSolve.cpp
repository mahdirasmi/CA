#include "Grid.h"
#include "Property.h"
#include "Cylinder.h"
#include "Vectors.h"
#include "Solver.h"
#include <iostream>

int main()
{

  double FCC=0;

  std::cout<<"Wht is your First cell layer height?"<<std::endl;
 std::cin>>FCC;

    Grid grid(
        30, 10,48,      
        30, 10, 30,       
        26.0, 20.0,FCC);    

      

grid.mesh_generation();


  Property property(1, 70.0, grid);
    Vectors vectors(grid,property);
    Cylinder cylinder(9, 10.0, grid, vectors);


 
   
  
    vectors.initilization_u();
    vectors.u_old = vectors.u;
    vectors.uupp = vectors.u; 
    vectors.u_next = vectors.u;
    vectors.v_old = vectors.v;
    vectors.vvpp = vectors.v;
    vectors.v_next = vectors.v;
   
  
  
   Solver solver(grid, property, vectors, cylinder);

   
    solver.solve(150.0);
     
    std::cout<<" =========================A======================================"<<std:: endl;

        for(int j=0; j<grid.getNy(); ++j){
    for(int i=0; i<grid.getNx(); ++i){

       
 
     if (vectors.v[j][i]==0) {
       // std::cout<<"i: "<<i<<" j: "<<j<<" v: "<<vectors.v[j][i]<<std::endl;
   }
  }}
  

    std::cout<<" =========================B======================================"<<std:: endl;





    solver.generate_report();






   double st = solver.compute_strouhal();
   double rms = solver.RMS(solver.CL_history);





   
      std::cout << "Strouhal number: " << st << std::endl;
      std::cout << "RMS of lift coefficient: " << rms << std::endl;

   

   std:: cout << "\n✅ Simulation complete!\n";


 
    return 0;
}