classdef SingleLayer < oBEM.BoundaryOperator
    %SINGLELAYER Galerkin matrix of the Laplace single layer potential
    %   V(i,j) = int_G int_G f_i(x) . f_j(y) / (4*pi*|x-y|) ds_y ds_x
    %   on a closed triangulated surface in 3D with flat or curved
    %   triangles. f are H1 functions, H(div)/H(curl) vector fields or their
    %   surface divergence/curl, see oBEM.BoundaryOperator (also for the
    %   quadrature, DOFs and assembly).
    %
    %   Example:
    %       mesh = oBEM.Geometry;
    %       mesh.load_surface_msh('Ball.msh');
    %       mesh.create_adjacency;
    %       fe = oBEM.elements.loadFE('H1_2D_Order_2');
    %       sl = oBEM.SingleLayer(mesh,fe);
    %       V  = sl.assemble;
    %   Vector single layer and the divergence part, e.g. for the EFIE:
    %       fe = oBEM.elements.loadFE('HDiv_2D_Order_0');
    %       Va = oBEM.SingleLayer(mesh,fe).assemble;
    %       Vd = oBEM.SingleLayer(mesh,fe,'div').assemble;

    properties
        % assembled Ndof x Ndof single layer matrix
        V;
    end

    methods
        function obj = SingleLayer(mesh, fe, field)
        %SINGLELAYER operator for the element fe on mesh; field 'value'
        %(default), 'div' (HDiv) or 'curl' (HCurl)
            if nargin < 3, field = 'value'; end
            obj@oBEM.BoundaryOperator(mesh,fe,field);
        end

        function V = assemble(obj)
        %ASSEMBLE assembles the single layer matrix V
            V = obj.assembleMatrix;
            obj.V = V;
        end

        function [G1,G2] = kernel(~, d, ~, ~)
        %KERNEL 1/(4*pi*|x-y|) (symmetric)
            G1 = reshape(1./(4*pi*vecnorm(d)),size(d,2),[]);
            G2 = G1;
        end

        function u = potential(obj, sigma, x, order)
        %POTENTIAL single layer potential of the density sigma (Ndof x 1)
        %   u(x) = int_G sigma(y) / (4*pi*|x-y|) ds_y
        %   for points x (N x 3) away from G; u is N x 3 for vector fields
        %   (vector potential), N x 1 otherwise. order: Gauss order of the
        %   triangle rule (default 4+p).
            if nargin < 4, order = 4+max(obj.fe.degree,1); end
            [X,W] = obj.triangleRule(order);
            y = obj.geometry(1:obj.mesh.Nint,X);
            fJ = obj.densityTimesJ(sigma,X);                        % m x Nq x Nint

            u = zeros(size(x,1),size(fJ,1));
            chunk = max(1,floor(2e7/(3*obj.mesh.Nint)));            % points per chunk
            for s = 1:chunk:size(x,1)
                c = s:min(s+chunk-1,size(x,1));
                xc = permute(x(c,:),[1 3 2]);                       % nc x 1 x 3
                for q = 1:numel(W)
                    yq = permute(y(:,q,:),[2 3 1]);                 % 1 x Nint x 3
                    r = vecnorm(xc - yq,2,3);
                    u(c,:) = u(c,:) + W(q)*(1./(4*pi*r))*reshape(fJ(:,q,:),size(fJ,1),[]).';
                end
            end
        end

        function g = gradPotential(obj, sigma, x, order)
        %GRADPOTENTIAL gradient of the single layer potential (N x 3)
        %   grad u(x) = -int_G sigma(y) (x-y) / (4*pi*|x-y|^3) ds_y
        %   for points x (N x 3) away from G, e.g. the electric field
        %   E = -grad u. Only for scalar densities. order: Gauss order of
        %   the triangle rule (default 4+p).
            if nargin < 4, order = 4+max(obj.fe.degree,1); end
            [X,W] = obj.triangleRule(order);
            y = obj.geometry(1:obj.mesh.Nint,X);
            fJ = obj.densityTimesJ(sigma,X);                        % 1 x Nq x Nint
            if size(fJ,1) ~= 1
                error('oBEM:SingleLayer:gradPotential','Only for scalar densities.');
            end

            g = zeros(size(x,1),3);
            chunk = max(1,floor(2e7/(3*obj.mesh.Nint)));            % points per chunk
            for s = 1:chunk:size(x,1)
                c = s:min(s+chunk-1,size(x,1));
                xc = permute(x(c,:),[1 3 2]);                       % nc x 1 x 3
                for q = 1:numel(W)
                    d = xc - permute(y(:,q,:),[2 3 1]);             % nc x Nint x 3
                    k = 1./(4*pi*vecnorm(d,2,3).^3);
                    wq = W(q)*reshape(fJ(1,q,:),[],1);
                    for i = 1:3
                        g(c,i) = g(c,i) - (d(:,:,i).*k)*wq;
                    end
                end
            end
        end
    end
end
