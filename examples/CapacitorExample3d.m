%% 3D plate capacitor with oBEM
% BEM version of the oFEM example CapacitorExample3d. Two conducting
% plates with the dimensions of the oFEM capacitor (0.01 x 0.01, distance
% 0.02) are held at -2.5 V and +2.5 V, the 5 V of the oFEM example split
% symmetrically around the potential at infinity. Unlike the oFEM
% example, a single dielectric fills all of space instead of two
% materials inside a closed box, so the field also spreads around the
% plates.
%
% The potential u solves the Laplace equation outside the plates with
% u = -2.5 V / +2.5 V on the plates and u -> 0 at infinity. It is written as a
% single layer potential
%
%   u(x) = int_G sigma(y) / (4*pi*|x-y|) ds_y,   V sigma = u on G,
%
% where sigma = q/epsilon is the surface charge density q on the plates
% divided by the permittivity.

close all
clear

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','source'));
setupPath

%% Creating the geometry
h = 1;                                  % refinement level
geo = fullfile(here,'capacitor3d.geo');
msh = fullfile(here,'capacitor3d.msh');
status = system(sprintf('gmsh "%s" -setnumber h %d -2 -format msh2 -o "%s" -v 0', ...
                        geo, h, msh));
assert(status==0,'CapacitorExample3d:gmsh','gmsh failed');

mesh = oBEM.Geometry;
mesh.load_surface_msh(msh);
mesh.create_adjacency;

%% Material: a single dielectric
eps0 = 8.8541878128e-12;                % vacuum permittivity in F/m
epsR = 4;                               % relative permittivity, e.g. glass
epsilon = eps0*epsR;

%% Choosing the function space and assembling the single layer operator
fe = oBEM.elements.loadFE('H1_2D_Order_1');
sl = oBEM.SingleLayer(mesh,fe);
V = sl.assemble;

%% Boundary conditions: potentials of the plates
left  = mesh.partElements('LeftPlate');
right = mesh.partElements('RightPlate');

uPlates = zeros(mesh.Nint,1);
uPlates(left)  = -2.5;                  % -2.5 V on the left plate
uPlates(right) =  2.5;                  % +2.5 V on the right plate

sigma = V\sl.loadVector(uPlates);

%% Charges and capacitance
% b{k}' * sigma is the integral of sigma over plate k
isLeft = zeros(mesh.Nint,1);  isLeft(left) = 1;
isRight = zeros(mesh.Nint,1); isRight(right) = 1;
b = {sl.loadVector(isLeft), sl.loadVector(isRight)};

Q = epsilon*[b{1}'*sigma; b{2}'*sigma];

% Maxwell capacitance matrix: 1 V on one plate, 0 V on the other
Cm = zeros(2);
for k = 1:2
    sk = V\b{k};
    Cm(:,k) = epsilon*[b{1}'*sk; b{2}'*sk];
end
% capacitance between the two plates of the isolated capacitor
C = (Cm(1,1)*Cm(2,2) - Cm(1,2)*Cm(2,1))/(Cm(1,1) + Cm(2,2) + Cm(1,2) + Cm(2,1));
Cpp = epsilon*0.01*0.01/0.02;           % parallel plate formula, no fringe field

fprintf('Mesh: %d triangles, %d unknowns\n', mesh.Nint, sl.Ndof);
fprintf('Charges: left plate %.4e C, right plate %.4e C\n', Q);
fprintf('Capacitance: %.4e F (parallel plate formula: %.4e F)\n', C, Cpp);

%% Potential and electric field in the plane z = 0.005
[X,Y] = meshgrid(linspace(-0.01,0.031,165), linspace(-0.01,0.02,121));
P = [X(:), Y(:), 0.005*ones(numel(X),1)];
U = reshape(sl.potential(sigma,P,8),size(X));

% E = -grad u = int_G sigma(y) (x-y) / (4*pi*|x-y|^3) ds_y
E = -sl.gradPotential(sigma,P,8);
Ex = reshape(E(:,1),size(X));
Ey = reshape(E(:,2),size(X));
Emag = reshape(vecnorm(E,2,2),size(X));

% inside the conductors E = 0
inPlate = (X>=-0.001 & X<=0 | X>=0.02 & X<=0.021) & Y>=0 & Y<=0.01;
Emag(inPlate) = NaN;

Ec = -sl.gradPotential(sigma,[0.01 0.005 0.005],8);
fprintf('Field in the centre between the plates: |E| = %.1f V/m (uniform field 5 V/0.02 m = 250 V/m)\n', ...
        norm(Ec));

figure
contourf(X,Y,U,40,'LineColor','none')
hold on
contour(X,Y,U,-2:0.5:2,'k','ShowText','on')
rectangle('Position',[-0.001 0 0.001 0.01],'FaceColor',[0.6 0.6 0.6])
rectangle('Position',[0.02 0 0.001 0.01],'FaceColor',[0.6 0.6 0.6])
axis equal tight
colormap(parula)
clim([-2.5 2.5])                        % points very close to the plates
                                        % overshoot slightly (quadrature)
cb = colorbar;
cb.Label.String = 'potential in V';
xlabel('x in m')
ylabel('y in m')
title('Potential in the plane z = 0.005')

figure
contourf(X,Y,log10(Emag),40,'LineColor','none')
hold on
hs = streamslice(X,Y,Ex,Ey,1.5);
set(hs,'Color','w')
rectangle('Position',[-0.001 0 0.001 0.01],'FaceColor',[0.6 0.6 0.6])
rectangle('Position',[0.02 0 0.001 0.01],'FaceColor',[0.6 0.6 0.6])
axis equal tight
colormap(parula)
clim(log10([20 5000]))                  % |E| grows towards the plate edges
cb = colorbar;
cb.Ticks = log10([20 50 100 200 500 1000 2000 5000]);
cb.TickLabels = string([20 50 100 200 500 1000 2000 5000]);
cb.Label.String = '|E| in V/m';
xlabel('x in m')
ylabel('y in m')
title('Electric field in the plane z = 0.005 (field lines: in-plane E)')
