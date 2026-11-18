%% Plane wave scattering by a perfectly conducting sphere (EFIE)
% A plane wave E_inc = x_hat*exp(1i*k*z) hits a perfectly conducting
% sphere of radius a = 1 with k*a = 2. The surface current j solves the
% electric field integral equation (oBEM.EFIE) with Raviart-Thomas (RWG)
% elements on curved triangles. The bistatic radar cross section is
% compared with the Mie series, and the total field |E_inc + E_s| is
% plotted in the plane y = 0.

close all
clear

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','source'));
setupPath

%% Geometry: unit sphere with quadratic (curved) triangles
geo = fullfile(here,'..','tests','sphere.geo');
msh = fullfile(here,'sphere.msh');
status = system(sprintf('gmsh "%s" -setnumber h 2 -setnumber o 2 -2 -format msh2 -o "%s" -v 0', ...
                        geo, msh));
assert(status==0,'EFIEScatteringSphere:gmsh','gmsh failed');

mesh = oBEM.Geometry;
mesh.load_surface_msh(msh);
mesh.create_adjacency;

%% Incident plane wave
k = 2;                                  % wavenumber, k*a = 2
Einc = @(x) [1 0 0].*exp(1i*k*x(:,3));

%% Solve the EFIE
fe = oBEM.elements.loadFE('HDiv_2D_Order_0');
efie = oBEM.EFIE(mesh,fe,k);
efie.assemble;
efie.solve(Einc);
fprintf('Mesh: %d triangles, %d unknowns\n', mesh.Nint, numel(efie.j));

%% Bistatic radar cross section in the E-plane (phi = 0) and H-plane (phi = 90)
th = linspace(0,pi,181)';
sigmaE = efie.rcs([sin(th) 0*th cos(th)]);
sigmaH = efie.rcs([0*th sin(th) cos(th)]);
[S1,S2] = oBEM.tools.miePECSphere(k,th);
mieE = 4*pi*abs(S2).^2/k^2;
mieH = 4*pi*abs(S1).^2/k^2;
fprintf('Backscattering RCS: %.4f pi a^2 (Mie %.4f pi a^2)\n', sigmaE(end)/pi, mieE(end)/pi);

figure
plot(th*180/pi,10*log10(sigmaE/pi),'b-',th*180/pi,10*log10(mieE/pi),'b--', ...
     th*180/pi,10*log10(sigmaH/pi),'r-',th*180/pi,10*log10(mieH/pi),'r--')
grid on
xlim([0 180])
xlabel('scattering angle \theta in degrees')
ylabel('\sigma / (\pi a^2) in dB')
legend('E-plane, EFIE','E-plane, Mie','H-plane, EFIE','H-plane, Mie','Location','north')
title(sprintf('Bistatic RCS of a PEC sphere, ka = %g',k))

%% Total field in the plane y = 0
% polar grid from r = 1.03: closer to the surface the quadrature of the
% field evaluation is not accurate
[R,T] = meshgrid(linspace(1.03,4.3,110),linspace(0,2*pi,241));
X = R.*sin(T);
Z = R.*cos(T);
P = [X(:), zeros(numel(X),1), Z(:)];
Etot = Einc(P) + efie.scatteredField(P);
Emag = reshape(vecnorm(Etot,2,2),size(X));

figure
pcolor(X,Z,Emag)
shading interp
hold on
rectangle('Position',[-1 -1 2 2],'Curvature',[1 1],'FaceColor',[0.6 0.6 0.6])
axis equal
axis([-3 3 -3 3])
clim([0 2])
cb = colorbar;
cb.Label.String = '|E| / |E_0|';
xlabel('x')
ylabel('z')
title('Total field |E| in the plane y = 0 (incident wave along +z)')
