% Single layer matrix on the ball surface mesh (ball.geo -> Ball.msh).

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','source'));
setupPath

mesh = oBEM.Geometry;
mesh.load_surface_msh(fullfile(here,'Ball.msh'));
mesh.create_adjacency;

fe = oBEM.elements.loadFE('H1_2D_Order_1');

sl = oBEM.SingleLayer(mesh,fe);
V = sl.assemble;
