// Unit sphere surface for the single layer convergence test.
// The refinement level h is passed from MATLAB, e.g.
//   gmsh sphere.geo -setnumber h 2 -2 -format msh2 -o sphere.msh
SetFactory("OpenCASCADE");

h=h;

Sphere(1) = {0, 0, 0, 1};

Physical Surface("M:Sphere") = {1};

Characteristic Length{:} = 0.5/h;
