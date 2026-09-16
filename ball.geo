// Gmsh project created on Mon Sep 14 13:42:28 2026
SetFactory("OpenCASCADE");
Sphere(1) = {0, 0, 0, 0.5, -Pi/2, Pi/2, 2*Pi};

Physical Surface("M:Sphere") = 1;

Characteristic Length{:} = 0.01;

Mesh 2;

Mesh.MshFileVersion = 2;

Save "Ball.msh";