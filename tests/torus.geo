// Torus surface (major radius 1, minor radius 0.4) for the single layer
// tests. Refinement level h and the optional geometry order o
// (1: flat, 2: 6-node, 3: 10-node curved triangles) are passed from MATLAB:
//   gmsh torus.geo -setnumber h 2 -setnumber o 2 -2 -format msh2 -o torus.msh
SetFactory("OpenCASCADE");

h=h;
DefineConstant[ o = 1 ];

Torus(1) = {0, 0, 0, 1, 0.4};

Physical Surface("M:Torus") = {1};

Mesh.MeshSizeMax = 0.5/h;
Mesh.MeshSizeFromCurvature = 0;

Mesh.ElementOrder = o;
