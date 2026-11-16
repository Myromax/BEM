classdef SingleLayer < handle
    %SINGLELAYER Galerkin matrix of the Laplace single layer potential
    %   V(i,j) = int_G int_G phi_i(x) phi_j(y) / (4*pi*|x-y|) ds_y ds_x
    %   for H1 elements of any order on a closed triangulated surface in 3D.
    %   The triangles may be flat or curved (mesh.geoOrder 2 or 3, gmsh
    %   6- and 10-node triangles); the geometry is the Lagrange
    %   interpolation of the element nodes, see geometry.
    %
    %   Pairs of elements are integrated depending on how they touch:
    %   identical, common edge, common vertex: Sauter-Schwab transformations
    %   disjoint: Duffy-collapsed tensor Gauss rule
    %
    %   Degrees of freedom: nodes 1..Nco, then (p-1) per edge, then the
    %   interior functions of every element, see dofs.
    %
    %   Example:
    %       mesh = oBEM.Geometry;
    %       mesh.load_surface_msh('Ball.msh');
    %       mesh.create_adjacency;
    %       fe = oBEM.elements.loadFE('H1_2D_Order_2');
    %       sl = oBEM.SingleLayer(mesh,fe);
    %       V  = sl.assemble;

    properties
        % oBEM.Geometry of a closed surface, create_adjacency must have run
        mesh;

        % oBEM.elements.H1Element on the reference triangle (0,0),(1,0),(0,1)
        fe;

        % quadrature orders, set from the element degree p in the
        % constructor. same, edge, vertex: Gauss order per direction of the
        % 4D Sauter-Schwab rules. disjoint: polynomial degree on each
        % triangle, see simplexRule.
        order;

        % (Nint, DOFsPerElement) local to global DOF map
        dofs;

        % number of global DOFs
        Ndof;

        % assembled Ndof x Ndof single layer matrix
        V;

        % (3, nN, Nint) coordinates of the geometry nodes of every element
        nodes;
    end

    methods
        function obj = SingleLayer(mesh, fe)
            obj.mesh = mesh;
            obj.fe = fe;
            if isempty(mesh.ed2el)
                mesh.create_adjacency;
            end
            p = fe.degree;
            % disjoint: symmetric triangle rules (degree <= 7) are accurate
            % enough for p <= 2; p = 3 needs degree 10 (Duffy rule), see
            % tests/sphereCurved and tests/torusTest
            if p <= 2
                dDisj = 5+p;
            else
                dDisj = 2*p+4;
            end
            obj.order = struct('same',4+p,'edge',4+p,'vertex',4+p,'disjoint',dDisj);
            obj.createDOFs;

            co = double(mesh.co);
            obj.nodes = reshape(co(:,:,mesh.elGeo'),3,size(mesh.elGeo,2),[]);
        end

        function createDOFs(obj)
        %CREATEDOFS local to global DOF map in the order of fe.phi:
        %   3 node functions, (p-1) functions per edge (degree outer, local
        %   edge 1-2, 1-3, 2-3 inner), then the interior functions
            m = obj.mesh;
            nE = obj.fe.degree-1;
            nI = obj.fe.DOFsPerElement-3-3*nE;

            D = m.el;
            for i = 0:nE-1
                D = [D, m.Nco + (m.el2ed-1)*nE + i+1]; %#ok<AGROW>
            end
            if nI > 0
                D = [D, m.Nco + m.Ned*nE + (0:m.Nint-1)'*nI + (1:nI)];
            end
            obj.dofs = D;
            obj.Ndof = m.Nco + m.Ned*nE + m.Nint*nI;
        end

        function V = assemble(obj)
        %ASSEMBLE assembles V from all four pair types
            V = zeros(obj.Ndof);

            [A,Ei,Ej] = obj.sameElement;
            V = obj.addBlocks(V,A,Ei,Ej);

            % each unordered pair appears once: add (i,j) and (j,i)
            for f = {@obj.sameEdge, @obj.sameVertex, @obj.disjoint}
                [A,Ei,Ej] = f{1}();
                V = obj.addBlocks(V,A,Ei,Ej);
                V = obj.addBlocks(V,pagetranspose(A),Ej,Ei);
            end
            obj.V = V;
        end

        function [A,Ei,Ej] = sameElement(obj, order)
        %SAMEELEMENT blocks for identical pairs i=j (6 Sauter-Schwab maps)
        %   Rows of A(:,:,p) belong to the DOFs Ei(p,:), columns to Ej(p,:).
            if nargin < 2, order = obj.order.same; end
            t = (1:obj.mesh.Nint)';
            R = obj.mesh.el;

            % (x1,x2,y1,y2) = xi * m_k * [1; eta1; eta1*eta2; eta1*eta2*eta3]
            m = cat(3, [1  0  0  0; 1 -1  1  0; 1  0  0 -1; 1 -1  0  0], ...
                       [1  0  0 -1; 1 -1  0  0; 1  0  0  0; 1 -1  1  0], ...
                       [1  0  0  0; 0  1 -1  1; 1  0 -1  0; 0  1 -1  0], ...
                       [1  0 -1  0; 0  1 -1  0; 1  0  0  0; 0  1 -1  1], ...
                       [1  0  0 -1; 0  1  0 -1; 1  0  0  0; 0  1 -1  0], ...
                       [1  0  0  0; 0  1 -1  0; 1  0  0 -1; 0  1  0 -1]);

            [w,l] = oBEM.tools.tensorQuad(4,order);
            xi = l(:,1); e1 = l(:,2); e2 = l(:,3); e3 = l(:,4);
            s = xi.*[ones(size(xi)), e1, e1.*e2, e1.*e2.*e3];

            P = zeros(6*numel(w),4);
            for k = 1:6
                P((k-1)*numel(w)+(1:numel(w)),:) = s*m(:,:,k)';
            end
            W = repmat(w.*xi.^3.*e1.^2.*e2,6,1);

            A = obj.pairIntegral(t,t,R,R,P,W);
            Ei = obj.dofs(t,:);
            Ej = Ei;
        end

        function [A,Ei,Ej] = sameEdge(obj, order)
        %SAMEEDGE blocks for pairs sharing one edge (5 Sauter-Schwab maps)
        %   Rows of A(:,:,p) belong to the DOFs Ei(p,:), columns to Ej(p,:).
            if nargin < 2, order = obj.order.edge; end
            pairs = obj.mesh.ed2el;
            Np = size(pairs,1);
            Ri = obj.mesh.el(pairs(:,1),:);
            Rj = obj.mesh.el(pairs(:,2),:);

            % reorder: Ri = [p q r], Rj = [p q s] with (p,q) the shared edge
            shared = Ri==Rj(:,1) | Ri==Rj(:,2) | Ri==Rj(:,3);
            assert(all(sum(shared,2)==2),'oBEM:SingleLayer:pairs', ...
                   'Every pair in ed2el must share exactly two nodes.');
            [~,perm] = sort(~shared,2);             % stable: shared nodes first
            Ri = Ri(sub2ind([Np 3],repmat((1:Np)',1,3),perm));
            Rj = [Ri(:,1:2), sum(Rj,2)-Ri(:,1)-Ri(:,2)];

            [w,l] = oBEM.tools.tensorQuad(4,order);
            xi = l(:,1); e1 = l(:,2); e2 = l(:,3); e3 = l(:,4);

            % (x1,x2,y1,y2), shared edge x2 = y2 = 0
            P = [xi,                xi.*e1.*e3,         xi.*(1-e1.*e2),     xi.*e1.*(1-e2)
                 xi,                xi.*e1,             xi.*(1-e1.*e2.*e3), xi.*e1.*e2.*(1-e3)
                 xi.*(1-e1.*e2),     xi.*e1.*(1-e2),     xi,                 xi.*e1.*e2.*e3
                 xi.*(1-e1.*e2.*e3), xi.*e1.*e2.*(1-e3), xi,                 xi.*e1
                 xi.*(1-e1.*e2.*e3), xi.*e1.*(1-e2.*e3), xi,                 xi.*e1.*e2];
            W = [w.*xi.^3.*e1.^2; repmat(w.*xi.^3.*e1.^2.*e2,4,1)];

            A = obj.pairIntegral(pairs(:,1),pairs(:,2),Ri,Rj,P,W);
            Ei = obj.dofs(pairs(:,1),:);
            Ej = obj.dofs(pairs(:,2),:);
        end

        function [A,Ei,Ej] = sameVertex(obj, order)
        %SAMEVERTEX blocks for pairs sharing one node (2 Sauter-Schwab maps)
        %   Rows of A(:,:,p) belong to the DOFs Ei(p,:), columns to Ej(p,:).
            if nargin < 2, order = obj.order.vertex; end
            pairs = obj.mesh.node2el;
            Ri = obj.mesh.el(pairs(:,1),:);
            Rj = obj.mesh.el(pairs(:,2),:);

            % reorder: shared node first in both
            shared = Ri==Rj(:,1) | Ri==Rj(:,2) | Ri==Rj(:,3);
            assert(all(sum(shared,2)==1),'oBEM:SingleLayer:pairs', ...
                   'Every pair in node2el must share exactly one node.');
            [~,ki] = max(shared,[],2);
            s = Ri(sub2ind(size(Ri),(1:size(Ri,1))',ki));
            [~,kj] = max(Rj==s,[],2);
            Ri = obj.rotateFirst(Ri,ki);
            Rj = obj.rotateFirst(Rj,kj);

            [w,l] = oBEM.tools.tensorQuad(4,order);
            xi = l(:,1); e1 = l(:,2); e2 = l(:,3); e3 = l(:,4);

            % (x1,x2,y1,y2), shared vertex x = y = (0,0)
            P = [xi,     xi.*e1,     xi.*e2, xi.*e2.*e3
                 xi.*e2, xi.*e2.*e3, xi,     xi.*e1];
            W = repmat(w.*xi.^3.*e2,2,1);

            A = obj.pairIntegral(pairs(:,1),pairs(:,2),Ri,Rj,P,W);
            Ei = obj.dofs(pairs(:,1),:);
            Ej = obj.dofs(pairs(:,2),:);
        end

        function [A,Ei,Ej] = disjoint(obj, order)
        %DISJOINT blocks for pairs without common nodes
        %   Smooth integrand: product of a triangle rule exact up to
        %   polynomial degree order on each triangle, see simplexRule.
        %   Rows of A(:,:,p) belong to the DOFs Ei(p,:), columns to Ej(p,:).
            if nargin < 2, order = obj.order.disjoint; end
            pairs = obj.mesh.disj;

            [X,w] = obj.simplexRule(order);
            [a,b] = ndgrid(1:numel(w));
            % points on T = {0<=x2<=x1<=1}: x1 = u+v, x2 = v
            P = [sum(X(a(:),:),2), X(a(:),2), sum(X(b(:),:),2), X(b(:),2)];
            W = w(a(:)).*w(b(:));

            A = obj.pairIntegral(pairs(:,1),pairs(:,2), ...
                    obj.mesh.el(pairs(:,1),:),obj.mesh.el(pairs(:,2),:),P,W);
            Ei = obj.dofs(pairs(:,1),:);
            Ej = obj.dofs(pairs(:,2),:);
        end

        function A = pairIntegral(obj, ti, tj, Ri, Rj, P, W)
        %PAIRINTEGRAL integrates the kernel for pairs of triangles
        %   A(:,:,p) = sum_q W(q) phi(x_q)'*phi(y_q) / (4*pi*|x_q-y_q|)
        %              * |detD_i| * |detD_j|
        %   ti, tj  element ids of the pairs
        %   Ri, Rj  their node lists, reordered as the transformation needs
        %   P       Nq x 4 points (x1,x2,y1,y2) on T = {0<=x2<=x1<=1}; node
        %           k of Ri/Rj sits at vertex k of T
        %   The points are mapped back to the original node order mesh.el,
        %   where the basis functions and the (possibly curved) geometry
        %   are evaluated, so A refers to the DOFs dofs(ti,:), dofs(tj,:).
        %   The back mapping permutes barycentric coordinates and keeps
        %   the area, so the weights W stay valid.

            % map T to the reference triangle: u = x1-x2, v = x2
            X = [P(:,1)-P(:,2), P(:,2)];
            Y = [P(:,3)-P(:,4), P(:,4)];
            Nq = numel(W);
            nb = obj.fe.DOFsPerElement;

            PS = perms(1:3);
            [~,ki] = ismember(obj.permOf(obj.mesh.el(ti,:),Ri),PS,'rows');
            [~,kj] = ismember(obj.permOf(obj.mesh.el(tj,:),Rj),PS,'rows');

            A = zeros(nb*nb,numel(ti));
            [grp,~,g] = unique([ki kj],'rows');
            chunk = max(1,floor(2e7/(3*Nq)));
            for k = 1:size(grp,1)
                Xo = obj.toOriginal(X,PS(grp(k,1),:));
                Yo = obj.toOriginal(Y,PS(grp(k,2),:));

                % K(q,a+nb*(b-1)) = phi_a(x_q)*phi_b(y_q)
                K = reshape(obj.basis(Xo).*reshape(obj.basis(Yo),Nq,1,nb),Nq,nb*nb);
                idx = find(g==k);

                % surface elements once per element of the group; the
                % points are cheaper to recompute per pair than to gather
                [ui,~,ii] = unique(ti(idx));
                [uj,~,jj] = unique(tj(idx));
                [~,Je] = obj.geometry(ui,Xo);                      % Nq x nu
                [~,Jf] = obj.geometry(uj,Yo);
                [~,Nx] = oBEM.tools.lagrangeTriangle(obj.mesh.geoOrder,Xo);
                [~,Ny] = oBEM.tools.lagrangeTriangle(obj.mesh.geoOrder,Yo);

                for s = 1:chunk:numel(idx)
                    c = s:min(s+chunk-1,numel(idx));
                    x = pagemtimes(obj.nodes(:,:,ti(idx(c))),Nx');  % 3 x Nq x nc
                    y = pagemtimes(obj.nodes(:,:,tj(idx(c))),Ny');
                    G = reshape(1./(4*pi*vecnorm(x-y)),Nq,[]);
                    A(:,idx(c)) = K'*(W.*G.*Je(:,ii(c)).*Jf(:,jj(c)));
                end
            end
            A = reshape(A,nb,nb,[]);
        end

        function [x,J] = geometry(obj, t, X)
        %GEOMETRY points x (3 x Nq x nt) and surface element J (Nq x nt,
        %|dx/du x dx/dv|) of the elements t at the reference points
        %X (Nq x 2), for flat and curved elements
            [~,N,dN] = oBEM.tools.lagrangeTriangle(obj.mesh.geoOrder,X);
            C = obj.nodes(:,:,t);
            x = pagemtimes(C,N');
            xu = pagemtimes(C,dN(:,:,1)');
            xv = pagemtimes(C,dN(:,:,2)');
            J = reshape(vecnorm(cross(xu,xv,1)),size(X,1),[]);
        end

        function Phi = basis(obj, X)
        %BASIS values of all basis functions at the reference points X:
        %Phi is Nq x DOFsPerElement
            Phi = zeros(size(X,1),obj.fe.DOFsPerElement);
            for q = 1:size(X,1)
                Phi(q,:) = obj.fe.phi{1}(X(q,1),X(q,2));
            end
        end

        function b = loadVector(obj, g, order)
        %LOADVECTOR b(i) = int_G g(x) phi_i(x) ds_x
        %   g is either a function handle taking an N x 3 matrix of points
        %   and returning N x 1 values, or an Nint x 1 vector of constant
        %   values per element (e.g. potentials of parts). order: Gauss
        %   order of the triangle rule (default 4+p).
            if nargin < 3, order = 4+obj.fe.degree; end
            [X,W] = obj.triangleRule(order);
            [x,J] = obj.geometry(1:obj.mesh.Nint,X);
            Phi = obj.basis(X);

            b = zeros(obj.mesh.Nint,obj.fe.DOFsPerElement);
            for q = 1:numel(W)
                if isnumeric(g)
                    gq = g(:);
                else
                    gq = g(permute(x(:,q,:),[3 1 2]));              % Nint x 3
                end
                b = b + W(q)*(gq.*J(q,:)').*Phi(q,:);
            end
            b = accumarray(obj.dofs(:),b(:),[obj.Ndof 1]);
        end

        function u = potential(obj, sigma, x, order)
        %POTENTIAL single layer potential of the density sigma (Ndof x 1)
        %   u(x) = int_G sigma(y) / (4*pi*|x-y|) ds_y
        %   for points x (N x 3) away from G. order: Gauss order of the
        %   triangle rule (default 4+p).
            if nargin < 4, order = 4+obj.fe.degree; end
            [X,W] = obj.triangleRule(order);
            [y,J] = obj.geometry(1:obj.mesh.Nint,X);
            f = obj.evaluate(sigma,X);                              % Nint x Nq

            u = zeros(size(x,1),1);
            chunk = max(1,floor(2e7/(3*obj.mesh.Nint)));            % points per chunk
            for s = 1:chunk:size(x,1)
                c = s:min(s+chunk-1,size(x,1));
                xc = permute(x(c,:),[1 3 2]);                       % nc x 1 x 3
                for q = 1:numel(W)
                    yq = permute(y(:,q,:),[2 3 1]);                 % 1 x Nint x 3
                    r = vecnorm(xc - yq,2,3);
                    u(c) = u(c) + W(q)*(1./(4*pi*r))*(f(:,q).*J(q,:)');
                end
            end
        end

        function g = gradPotential(obj, sigma, x, order)
        %GRADPOTENTIAL gradient of the single layer potential (N x 3)
        %   grad u(x) = -int_G sigma(y) (x-y) / (4*pi*|x-y|^3) ds_y
        %   for points x (N x 3) away from G, e.g. the electric field
        %   E = -grad u. order: Gauss order of the triangle rule
        %   (default 4+p).
            if nargin < 4, order = 4+obj.fe.degree; end
            [X,W] = obj.triangleRule(order);
            [y,J] = obj.geometry(1:obj.mesh.Nint,X);
            f = obj.evaluate(sigma,X);                              % Nint x Nq

            g = zeros(size(x,1),3);
            chunk = max(1,floor(2e7/(3*obj.mesh.Nint)));            % points per chunk
            for s = 1:chunk:size(x,1)
                c = s:min(s+chunk-1,size(x,1));
                xc = permute(x(c,:),[1 3 2]);                       % nc x 1 x 3
                for q = 1:numel(W)
                    d = xc - permute(y(:,q,:),[2 3 1]);             % nc x Nint x 3
                    k = 1./(4*pi*vecnorm(d,2,3).^3);
                    wq = W(q)*(f(:,q).*J(q,:)');
                    for i = 1:3
                        g(c,i) = g(c,i) - (d(:,:,i).*k)*wq;
                    end
                end
            end
        end

        function f = evaluate(obj, sigma, X)
        %EVALUATE values of the discrete function sigma (Ndof x 1) at the
        %reference points X (Nq x 2) of every element: f is Nint x Nq
            f = sigma(obj.dofs)*obj.basis(X)';
        end
    end

    methods (Static)
        function [X,W] = triangleRule(order)
        %TRIANGLERULE Duffy-collapsed Gauss rule on the reference triangle
        %(0,0),(1,0),(0,1). X is Nq x 2, the weights W sum to 1/2.
            [w,l] = oBEM.tools.tensorQuad(2,order);
            X = [l(:,1).*(1-l(:,2)), l(:,1).*l(:,2)];
            W = w.*l(:,1);
        end

        function [X,W] = simplexRule(degree)
        %SIMPLEXRULE rule on the reference triangle (0,0),(1,0),(0,1) exact
        %for polynomials up to the given degree: the symmetric rules of
        %oBEM.tools.gaussSimplex up to degree 7 (fewer points), above that
        %the Duffy-collapsed Gauss rule, which is exact up to degree 2n-2
        %with n points per direction. X is Nq x 2, W sums to 1/2.
            if degree <= 7
                [W,l] = oBEM.tools.gaussSimplex(2,max(degree,1));
                W = W(:);
                X = reshape(l,2,[])';
            else
                [X,W] = oBEM.SingleLayer.triangleRule(ceil(degree/2)+1);
            end
        end
    end

    methods (Static, Access = private)
        function Xo = toOriginal(X, perm)
        % reference points X given for the reordered nodes E(perm) mapped
        % to the original node order E: lambda(perm) = lambda'
            lam = zeros(size(X,1),3);
            lam(:,perm) = [1-X(:,1)-X(:,2), X(:,1), X(:,2)];
            Xo = lam(:,2:3);
        end

        function V = addBlocks(V, A, Ei, Ej)
        % scatter-add A(:,:,p) at rows Ei(p,:), columns Ej(p,:)
            nb = size(A,1);
            [a,b] = ndgrid(1:nb);
            I = Ei(:,a(:))';
            J = Ej(:,b(:))';
            V = V + accumarray([I(:) J(:)],A(:),size(V));
        end

        function E = rotateFirst(E, k)
        % cyclically rotate each row so that column k becomes column 1
            idx = mod([k, k+1, k+2]-1,3)+1;
            E = E(sub2ind(size(E),repmat((1:size(E,1))',1,3),idx));
        end

        function perm = permOf(E, R)
        % perm(p,:) such that R(p,:) = E(p,perm(p,:))
            perm = zeros(size(R));
            for k = 1:3
                [~,perm(:,k)] = max(E==R(:,k),[],2);
            end
        end
    end
end
