// Plate capacitor for the BEM example CapacitorExample3d.
// Same dimensions as the oFEM example (geometry/planarCapacitor3D.geo):
// the two electrodes are the end faces of the 0.02 x 0.01 x 0.01 box,
// here as conducting plates of thickness t in a homogeneous dielectric.
// The refinement level h can be passed from MATLAB:
//   gmsh capacitor3d.geo -setnumber h 2 -2 -format msh2 -o capacitor3d.msh
SetFactory("OpenCASCADE");

DefineConstant[ h = 1 ];

width = 0.02;
hight = 0.01;
depth = 0.01;
t = 0.001;

Box(1) = {-t, 0, 0, t, hight, depth};
Box(2) = {width, 0, 0, t, hight, depth};

Physical Surface("M:LeftPlate") = Boundary{ Volume{1}; };
Physical Surface("M:RightPlate") = Boundary{ Volume{2}; };

Mesh.MeshSizeMax = hight/(10*h);
