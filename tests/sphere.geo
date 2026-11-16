// Unit sphere surface for the single layer tests.
// The refinement level h is passed from MATLAB, e.g.
//   gmsh sphere.geo -setnumber h 2 -2 -format msh2 -o sphere.msh
// The geometry order o (1: flat, 2: 6-node, 3: 10-node curved triangles)
// is optional and defaults to 1:
//   gmsh sphere.geo -setnumber h 2 -setnumber o 2 -2 -format msh2 -o sphere.msh
SetFactory("OpenCASCADE");

h=h;
DefineConstant[ o = 1 ];

Sphere(1) = {0, 0, 0, 1};

Physical Surface("M:Sphere") = {1};

Characteristic Length{:} = 0.5/h;

Mesh.ElementOrder = o;
