% Single layer matrix on the ball surface mesh (ball.geo -> Ball.msh).
% Needs the BEM repo root and oFEM (source/ and source/gmsh/unix) on the path.

mesh = oBEM.Geometry;
mesh.load_surface_msh('Ball.msh');
mesh.create_adjacency;

fe = oBEM.elements.loadFE('H1_2D_Order_1');

sl = oBEM.SingleLayer(mesh,fe);
V = sl.assemble;
