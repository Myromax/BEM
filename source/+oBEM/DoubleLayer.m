classdef DoubleLayer < oBEM.BoundaryOperator
    %DOUBLELAYER Galerkin matrix of the Laplace double layer potential
    %   K(i,j) = int_G int_G phi_i(x) dG/dn_y(x,y) phi_j(y) ds_y ds_x
    %   with G(x,y) = 1/(4*pi*|x-y|) and the outer normal n_y, i.e.
    %   dG/dn_y(x,y) = (x-y).n_y / (4*pi*|x-y|^3),
    %   for H1 elements of any order on a closed triangulated surface in 3D
    %   with flat or curved triangles. Quadrature, DOFs and assembly: see
    %   oBEM.BoundaryOperator. The outer normals come from mesh.elOrient
    %   (Geometry.orient).
    %
    %   Jump relations of the double layer potential W (see potential):
    %   interior trace (-1/2 + K), exterior trace (1/2 + K). With the
    %   Galerkin matrices V, K and the mass matrix M (BoundaryOperator.mass)
    %   the interior Dirichlet problem for u with g = u on G gives the
    %   Neumann data t = du/dn from the direct formulation
    %       V t = (M/2 + K) g,     u = V~ t - W g inside.
    %
    %   Example:
    %       mesh = oBEM.Geometry;
    %       mesh.load_surface_msh('Ball.msh');
    %       mesh.create_adjacency;
    %       fe = oBEM.elements.loadFE('H1_2D_Order_1');
    %       dl = oBEM.DoubleLayer(mesh,fe);
    %       K  = dl.assemble;

    properties
        % assembled Ndof x Ndof double layer matrix
        K;
    end

    methods
        function obj = DoubleLayer(mesh, fe)
            obj@oBEM.BoundaryOperator(mesh,fe);
            obj.symmetric = false;
            obj.needsNormals = true;
        end

        function K = assemble(obj)
        %ASSEMBLE assembles the double layer matrix K
            K = obj.assembleMatrix;
            obj.K = K;
        end

        function [G1,G2] = kernel(~, d, Jx, Jy, Nx, Ny)
        %KERNEL G1 = (x-y).n_y/(4*pi*|x-y|^3) Jx Jy and the swapped kernel
        %G2 = (y-x).n_x/(4*pi*|x-y|^3) Jx Jy; Nx, Ny contain the surface
        %elements already
            r3 = 4*pi*vecnorm(d).^3;
            G1 = reshape(sum(d.*Ny,1)./r3,size(Jx)).*Jx;
            G2 = reshape(-sum(d.*Nx,1)./r3,size(Jx)).*Jy;
        end

        function u = potential(obj, g, x, order)
        %POTENTIAL double layer potential of the density g (Ndof x 1)
        %   (W g)(x) = int_G (x-y).n_y / (4*pi*|x-y|^3) g(y) ds_y
        %   for points x (N x 3) away from G. order: Gauss order of the
        %   triangle rule (default 4+p).
            if nargin < 4, order = 4+obj.fe.degree; end
            [X,W] = obj.triangleRule(order);
            [y,~,N] = obj.geometry(1:obj.mesh.Nint,X);
            f = obj.evaluate(g,X);                                  % Nint x Nq

            u = zeros(size(x,1),1);
            chunk = max(1,floor(2e7/(3*obj.mesh.Nint)));            % points per chunk
            for s = 1:chunk:size(x,1)
                c = s:min(s+chunk-1,size(x,1));
                xc = permute(x(c,:),[1 3 2]);                       % nc x 1 x 3
                for q = 1:numel(W)
                    d = xc - permute(y(:,q,:),[2 3 1]);             % nc x Nint x 3
                    dn = sum(d.*permute(N(:,q,:),[2 3 1]),3);       % (x-y).n_y J
                    u(c) = u(c) + W(q)*(dn./(4*pi*vecnorm(d,2,3).^3))*f(:,q);
                end
            end
        end
    end
end
