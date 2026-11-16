classdef SingleLayer < handle
    %SINGLELAYER Galerkin matrix of the Laplace single layer potential
    %   V(i,j) = int_G int_G phi_i(x) phi_j(y) / (4*pi*|x-y|) ds_y ds_x
    %   for H1 elements on a closed triangulated surface in 3D.
    %
    %   Pairs of elements are integrated depending on how they touch:
    %   identical, common edge, common vertex: Sauter-Schwab transformations
    %   disjoint: Duffy-collapsed tensor Gauss rule
    %
    %   Example:
    %       mesh = oBEM.Geometry;
    %       mesh.load_surface_msh('Ball.msh');
    %       mesh.create_adjacency;
    %       fe = oBEM.elements.loadFE('H1_2D_Order_1');
    %       sl = oBEM.SingleLayer(mesh,fe);
    %       V  = sl.assemble;

    properties
        % oBEM.Geometry of a closed surface, create_adjacency must have run
        mesh;

        % oBEM.elements.H1Element on the reference triangle (0,0),(1,0),(0,1)
        fe;

        % Gauss order per direction of the 4D rules for each pair type
        order = struct('same',5,'edge',5,'vertex',5,'disjoint',4);

        % assembled Nco x Nco single layer matrix
        V;
    end

    methods
        function obj = SingleLayer(mesh, fe)
            obj.mesh = mesh;
            obj.fe = fe;
            if isempty(mesh.ed2el)
                mesh.create_adjacency;
            end
        end

        function V = assemble(obj)
        %ASSEMBLE assembles V from all four pair types
            V = zeros(obj.mesh.Nco);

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
        %   Rows of A(:,:,p) belong to Ei(p,:), columns to Ej(p,:).
            if nargin < 2, order = obj.order.same; end
            Ei = obj.mesh.el;
            Ej = Ei;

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

            A = obj.pairIntegral(Ei,Ej,P,W);
        end

        function [A,Ei,Ej] = sameEdge(obj, order)
        %SAMEEDGE blocks for pairs sharing one edge (5 Sauter-Schwab maps)
        %   The nodes are reordered so that the shared edge is local edge
        %   1-2 in both triangles. Rows of A(:,:,p) belong to Ei(p,:),
        %   columns to Ej(p,:).
            if nargin < 2, order = obj.order.edge; end
            pairs = obj.mesh.ed2el;
            Np = size(pairs,1);
            Ei = obj.mesh.el(pairs(:,1),:);
            Ej = obj.mesh.el(pairs(:,2),:);

            % reorder: Ei = [p q r], Ej = [p q s] with (p,q) the shared edge
            shared = Ei==Ej(:,1) | Ei==Ej(:,2) | Ei==Ej(:,3);
            assert(all(sum(shared,2)==2),'oBEM:SingleLayer:pairs', ...
                   'Every pair in ed2el must share exactly two nodes.');
            [~,perm] = sort(~shared,2);             % stable: shared nodes first
            Ei = Ei(sub2ind([Np 3],repmat((1:Np)',1,3),perm));
            Ej = [Ei(:,1:2), sum(Ej,2)-Ei(:,1)-Ei(:,2)];

            [w,l] = oBEM.tools.tensorQuad(4,order);
            xi = l(:,1); e1 = l(:,2); e2 = l(:,3); e3 = l(:,4);

            % (x1,x2,y1,y2), shared edge x2 = y2 = 0
            P = [xi,                xi.*e1.*e3,         xi.*(1-e1.*e2),     xi.*e1.*(1-e2)
                 xi,                xi.*e1,             xi.*(1-e1.*e2.*e3), xi.*e1.*e2.*(1-e3)
                 xi.*(1-e1.*e2),     xi.*e1.*(1-e2),     xi,                 xi.*e1.*e2.*e3
                 xi.*(1-e1.*e2.*e3), xi.*e1.*e2.*(1-e3), xi,                 xi.*e1
                 xi.*(1-e1.*e2.*e3), xi.*e1.*(1-e2.*e3), xi,                 xi.*e1.*e2];
            W = [w.*xi.^3.*e1.^2; repmat(w.*xi.^3.*e1.^2.*e2,4,1)];

            A = obj.pairIntegral(Ei,Ej,P,W);
        end

        function [A,Ei,Ej] = sameVertex(obj, order)
        %SAMEVERTEX blocks for pairs sharing one node (2 Sauter-Schwab maps)
        %   The nodes are reordered so that the shared node is local node
        %   1 in both triangles. Rows of A(:,:,p) belong to Ei(p,:),
        %   columns to Ej(p,:).
            if nargin < 2, order = obj.order.vertex; end
            pairs = obj.mesh.node2el;
            Ei = obj.mesh.el(pairs(:,1),:);
            Ej = obj.mesh.el(pairs(:,2),:);

            shared = Ei==Ej(:,1) | Ei==Ej(:,2) | Ei==Ej(:,3);
            assert(all(sum(shared,2)==1),'oBEM:SingleLayer:pairs', ...
                   'Every pair in node2el must share exactly one node.');
            [~,ki] = max(shared,[],2);
            s = Ei(sub2ind(size(Ei),(1:size(Ei,1))',ki));
            [~,kj] = max(Ej==s,[],2);
            Ei = obj.rotateFirst(Ei,ki);
            Ej = obj.rotateFirst(Ej,kj);

            [w,l] = oBEM.tools.tensorQuad(4,order);
            xi = l(:,1); e1 = l(:,2); e2 = l(:,3); e3 = l(:,4);

            % (x1,x2,y1,y2), shared vertex x = y = (0,0)
            P = [xi,     xi.*e1,     xi.*e2, xi.*e2.*e3
                 xi.*e2, xi.*e2.*e3, xi,     xi.*e1];
            W = repmat(w.*xi.^3.*e2,2,1);

            A = obj.pairIntegral(Ei,Ej,P,W);
        end

        function [A,Ei,Ej] = disjoint(obj, order)
        %DISJOINT blocks for pairs without common nodes
        %   Smooth integrand: Duffy-collapsed Gauss rule x = (a, a*b) on
        %   each triangle. Rows of A(:,:,p) belong to Ei(p,:), columns to
        %   Ej(p,:).
            if nargin < 2, order = obj.order.disjoint; end
            pairs = obj.mesh.disj;
            Ei = obj.mesh.el(pairs(:,1),:);
            Ej = obj.mesh.el(pairs(:,2),:);

            [w,l] = oBEM.tools.tensorQuad(4,order);
            P = [l(:,1), l(:,1).*l(:,2), l(:,3), l(:,3).*l(:,4)];
            W = w.*l(:,1).*l(:,3);

            A = obj.pairIntegral(Ei,Ej,P,W);
        end

        function A = pairIntegral(obj, Ei, Ej, P, W)
        %PAIRINTEGRAL integrates the kernel for pairs of triangles
        %   A(:,:,p) = sum_q W(q) phi(x_q)'*phi(y_q) / (4*pi*|x_q-y_q|)
        %              * |detD_i| * |detD_j|
        %   P is Nq x 4 with points (x1,x2,y1,y2) on T = {0<=x2<=x1<=1};
        %   local node k of Ei/Ej sits at vertex k of T, i.e. at vertex k
        %   of the reference triangle (0,0),(1,0),(0,1).

            % map T to the reference triangle: u = x1-x2, v = x2
            X = [P(:,1)-P(:,2), P(:,2)];
            Y = [P(:,3)-P(:,4), P(:,4)];

            [ci,Di,di] = obj.triGeometry(Ei);
            [cj,Dj,dj] = obj.triGeometry(Ej);

            A = zeros(3,3,size(Ei,1));
            for q = 1:numel(W)
                phii = obj.fe.phi{1}(X(q,1),X(q,2));
                phij = obj.fe.phi{1}(Y(q,1),Y(q,2));
                d = (ci + pagemtimes(Di,X(q,:)')) - (cj + pagemtimes(Dj,Y(q,:)'));
                A = A + W(q)*(phii'*phij)./(4*pi*vecnorm(d));
            end
            A = A.*di.*dj;
        end

        function [c,D,detD] = triGeometry(obj, E)
        %TRIGEOMETRY origin c, Jacobian D (3x2) and |det| = 2*area for the
        %triangles with node lists E (Np x 3)
            co = double(obj.mesh.co);
            c = co(:,:,E(:,1));
            D = [co(:,:,E(:,2))-c, co(:,:,E(:,3))-c];
            detD = vecnorm(cross(D(:,1,:),D(:,2,:)));
        end

        function b = loadVector(obj, g, order)
        %LOADVECTOR b(i) = int_G g(x) phi_i(x) ds_x
        %   g is a function handle taking an N x 3 matrix of points and
        %   returning N x 1 values. order: Gauss order of the triangle rule
        %   (default 5).
            if nargin < 3, order = 5; end
            [X,W] = obj.triangleRule(order);
            [c,D,detD] = obj.triGeometry(obj.mesh.el);

            b = zeros(obj.mesh.Nint,3);
            for q = 1:numel(W)
                x = permute(c + pagemtimes(D,X(q,:)'),[3 1 2]);     % Nint x 3
                b = b + W(q)*g(x).*obj.fe.phi{1}(X(q,1),X(q,2));
            end
            b = accumarray(obj.mesh.el(:),reshape(b.*detD(:),[],1),[obj.mesh.Nco 1]);
        end

        function u = potential(obj, sigma, x, order)
        %POTENTIAL single layer potential of the nodal density sigma
        %   u(x) = int_G sigma(y) / (4*pi*|x-y|) ds_y
        %   for points x (N x 3) away from G. order: Gauss order of the
        %   triangle rule (default 5).
            if nargin < 4, order = 5; end
            [X,W] = obj.triangleRule(order);
            [c,D,detD] = obj.triGeometry(obj.mesh.el);
            s = sigma(obj.mesh.el);                                 % Nint x 3

            u = zeros(size(x,1),1);
            for q = 1:numel(W)
                y = permute(c + pagemtimes(D,X(q,:)'),[3 1 2]);     % Nint x 3
                sy = (s*obj.fe.phi{1}(X(q,1),X(q,2))').*detD(:);
                r = vecnorm(permute(x,[1 3 2]) - permute(y,[3 1 2]),2,3);
                u = u + W(q)*(1./(4*pi*r))*sy;
            end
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
    end

    methods (Static, Access = private)
        function V = addBlocks(V, A, Ei, Ej)
        % scatter-add A(:,:,p) at rows Ei(p,:), columns Ej(p,:)
            [a,b] = ndgrid(1:3);
            I = Ei(:,a(:))';
            J = Ej(:,b(:))';
            V = V + accumarray([I(:) J(:)],A(:),size(V));
        end

        function E = rotateFirst(E, k)
        % cyclically rotate each row so that column k becomes column 1
            idx = mod([k, k+1, k+2]-1,3)+1;
            E = E(sub2ind(size(E),repmat((1:size(E,1))',1,3),idx));
        end
    end
end
