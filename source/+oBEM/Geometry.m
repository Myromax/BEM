classdef Geometry < handle
    %GEOMETRY closed triangulated surface in 3D with flat or curved
    %triangles (geometry order 1-3), loaded from a gmsh v2 .msh file.
    %
    %   mesh = oBEM.Geometry;
    %   mesh.load_surface_msh('sphere.msh');
    %   mesh.create_adjacency;      % pairs of elements and outer normals

    properties (SetAccess=public)
        % 3 x 1 x Nnodes coordinates; the vertex nodes come first (1..Nco),
        % the additional nodes of curved elements follow
        co;

        % number of vertex nodes
        Nco;

        % Nint x 3 vertex nodes of every triangle
        el;

        % Nint x nN all geometry nodes of every triangle in gmsh order
        % (nN = 3, 6, 10 for geoOrder 1, 2, 3)
        elGeo;

        % geometry order: 1 flat, 2 six-node, 3 ten-node triangles
        geoOrder = 1;

        % number of triangles
        Nint;

        % physical surfaces "M:<name>": parts{1,i} name, parts{2,i}
        % material index (1), parts{3,i} indices of its triangles
        parts;

        % Ned x 2 edges (nodes ascending), Nint x 3 element to edge map for
        % the local edges 1-2, 1-3, 2-3 and the number of edges
        ed;
        el2ed;
        Ned;

        % pairs of elements sharing an edge (ed2el, row k for edge k), one
        % node (node2el) or no node (disj); set by create_adjacency
        ed2el;
        node2el;
        disj;

        % Nint x 1, +1/-1 so that elOrient(e) * (dx/du x dx/dv) is the
        % outer normal of element e; set by orient
        elOrient;
    end

    methods
        function load_surface_msh(obj,msh_file_name)
        %LOAD_SURFACE_MSH loads a triangulated surface in 3D from a gmsh
        %v2 ASCII .msh file. Triangles with two tags are read: flat (gmsh
        %type 2) or curved with 6 (type 9) or 10 (type 21) nodes, all of
        %one type. Unlike load_from_msh the z coordinate is kept.
        %The nodes are renumbered so that the vertex nodes come first
        %(1..Nco); the additional nodes of curved elements follow in co.
        %Physical surfaces named "M:<name>" become parts as in
        %load_from_msh: parts{1,i} name, parts{2,i} material (1),
        %parts{3,i} indices of its triangles.
            [filepath,filename,fileext] = fileparts(msh_file_name);
            if fileext==""
                msh_file_name = fullfile(char(filepath),char(strcat(filename,".msh")));
            end
            if ~exist(msh_file_name,'file')
                error('ofem:mesh:FileNotFound','msh-file "%s" not found.\n',msh_file_name);
            end

            data = readcell(msh_file_name,"FileType","text",Delimiter=' ');
            isTag = cellfun(@ischar,data(:,1));

            j = find(isTag & strcmp(data(:,1),'$Nodes'),1);
            nNodes = data{j+1,1};
            coords = cell2mat(data(j+2:j+1+nNodes,2:4));

            j = find(isTag & strcmp(data(:,1),'$Elements'),1);
            rows = data(j+2:j+1+data{j+1,1},:);
            types = cell2mat(rows(:,2));
            triTypes = [2 9 21];                    % geometry order 1, 2, 3
            present = find(ismember(triTypes,types));
            if numel(present)~=1
                error('ofem:mesh:InvalidMesh', ...
                      'Exactly one triangle type (msh 2, 9 or 21) expected.');
            end
            g = present;
            nN = size(oBEM.tools.lagrangeTriangle(g),1);
            isTri = types==triTypes(g);
            if any(cell2mat(rows(isTri,3))~=2)
                error('ofem:mesh:InvalidMesh','Triangles must have exactly two tags.');
            end
            tri = cell2mat(rows(isTri,5+(1:nN)));

            % renumber: vertex nodes first, then edge/interior nodes
            vert = unique(tri(:,1:3));
            rest = setdiff(unique(tri),vert);
            order = [vert; rest];
            map = zeros(nNodes,1);
            map(order) = 1:numel(order);

            obj.co = reshape(coords(order,:)',3,1,[]);
            obj.elGeo = map(tri);
            obj.el = obj.elGeo(:,1:3);
            obj.geoOrder = g;
            obj.Nco = numel(vert);
            obj.Nint = size(obj.el,1);

            % parts from the physical surfaces "M:<name>"
            phys = cell2mat(rows(isTri,4));
            obj.parts = {};
            j = find(isTag & strcmp(data(:,1),'$PhysicalNames'),1);
            if ~isempty(j)
                for k = j+2:j+1+data{j+1,1}
                    name = erase(string(data{k,3}),'"');
                    if data{k,1}==2 && startsWith(name,'M:')
                        obj.parts(:,end+1) = {char(extractAfter(name,2)); 1; ...
                                              find(phys==data{k,2})'};
                    end
                end
            end
        end

        function idx = partElements(obj, name)
        %PARTELEMENTS indices of the elements of the part called name
            k = find(strcmp(obj.parts(1,:),name),1);
            if isempty(k)
                error('ofem:mesh:UnknownPart','Part "%s" not found.',name);
            end
            idx = obj.parts{3,k};
        end

        function create_edges(obj)
        %CREATE_EDGES edges ed (nodes ascending) and the element to edge
        %map el2ed for the local edges 1-2, 1-3, 2-3
            Nt = size(obj.el,1);
            ed = sort(reshape(obj.el(:,[1 2 1 3 2 3])',2,[])',2);
            [obj.ed,~,ic] = unique(ed,'rows','legacy');
            obj.el2ed = reshape(ic,3,Nt)';
            obj.Ned = size(obj.ed,1);
        end

        function create_adjacency(obj)
        %CREATE_ADJACENCY sorts all pairs of elements of a closed surface
        %mesh by the number of shared nodes into ed2el (edge), node2el
        %(single node) and disj (none). Identical pairs are i=j.
        %The nodes of every element are sorted ascending first, so each
        %edge is oriented from the lower to the higher global node in all
        %its elements (needed for odd edge functions of higher order).
        %The geometry nodes elGeo are permuted along with the vertices.
            if isempty(obj.elGeo)
                obj.elGeo = obj.el;
                obj.geoOrder = 1;
            end
            [obj.el,perm] = sort(obj.el,2);
            obj.elGeo = obj.permuteGeoNodes(obj.elGeo,perm,obj.geoOrder);
            obj.create_edges;

            % every edge of a closed surface belongs to exactly 2 elements
            [~,idx] = sort(obj.el2ed(:));
            obj.ed2el = sort(reshape(mod(idx-1,obj.Nint)+1,2,[]),1)';

            % all pairs of elements around each node
            [~,ind] = sort(obj.el(:));
            tris = mod(ind-1,obj.Nint)+1;
            cnt = accumarray(obj.el(:),1,[obj.Nco 1]);
            last = cumsum(cnt);
            first = last-cnt+1;
            pairs = cell(obj.Nco,1);
            for i = 1:obj.Nco
                t = tris(first(i):last(i));
                if numel(t) > 1
                    pairs{i} = nchoosek(t,2);
                end
            end

            % edge neighbours share two nodes -> remove duplicates and edges
            obj.node2el = unique(sort(vertcat(pairs{:}),2),'rows');
            obj.node2el = setdiff(obj.node2el,obj.ed2el,'rows');

            obj.disj = setdiff(nchoosek(1:obj.Nint,2),[obj.ed2el;obj.node2el],'rows');

            obj.orient;
        end

        function orient(obj)
        %ORIENT sets elOrient so that elOrient(e) * (dx/du x dx/dv), with
        %the node order el, is the outer normal of element e.
        %Neighbouring elements must run through their common edge in
        %opposite directions; every connected component of the surface is
        %then turned so that its enclosed volume (1/3) int x.n ds is
        %positive. Components inside other components (cavities) are not
        %detected and also get normals pointing away from their inside.
        %Called by create_adjacency.

            % direction of the local edges 1-2, 1-3, 2-3 in the cycle 1-2-3-1
            dLoc = [1 -1 1];
            e1 = obj.ed2el(:,1);
            e2 = obj.ed2el(:,2);
            [~,k1] = max(obj.el2ed(e1,:)==(1:obj.Ned)',[],2);
            [~,k2] = max(obj.el2ed(e2,:)==(1:obj.Ned)',[],2);
            rel = -dLoc(k1)'.*dLoc(k2)';           % elOrient(e2) = rel*elOrient(e1)

            G = graph(e1,e2);
            S = sparse([e1;e2],[e2;e1],[rel;rel],obj.Nint,obj.Nint);
            comp = conncomp(G)';
            o = zeros(obj.Nint,1);
            for c = 1:max(comp)
                seed = find(comp==c,1);
                o(seed) = 1;
                tree = bfsearch(G,seed,'edgetonew');
                for k = 1:size(tree,1)
                    o(tree(k,2)) = o(tree(k,1))*S(tree(k,1),tree(k,2));
                end
            end
            if any(o(e1).*o(e2) ~= rel)
                error('ofem:mesh:InvalidMesh','The surface is not orientable.');
            end

            % outward: positive enclosed volume per component (rule exact
            % for the polynomial x.(x_u x x_v) of degree 3*geoOrder-2 <= 7)
            [w,l] = oBEM.tools.gaussSimplex(2,7);
            [~,N,dN] = oBEM.tools.lagrangeTriangle(obj.geoOrder,reshape(l,2,[])');
            coords = double(obj.co);
            C = reshape(coords(:,:,obj.elGeo'),3,size(obj.elGeo,2),[]);
            x = pagemtimes(C,N');
            n = cross(pagemtimes(C,dN(:,:,1)'),pagemtimes(C,dN(:,:,2)'),1);
            vol = o.*reshape(sum(dot(x,n,1).*w(:)',2),[],1)/3;
            flip = accumarray(comp,vol) < 0;
            o(flip(comp)) = -o(flip(comp));

            obj.elOrient = o;
        end

    end

    methods (Static, Access = private)
        function E = permuteGeoNodes(E, perm, g)
        %PERMUTEGEONODES reorders the geometry nodes E (Nint x nN) of each
        %element after its vertices were reordered as new vertex k = old
        %vertex perm(:,k): new node j is the old node at the same point.
            B = oBEM.tools.lagrangeTriangle(g);
            bary = @(X) [1-X(:,1)-X(:,2), X(:,1), X(:,2)];
            PS = perms(1:3);
            [~,kp] = ismember(perm,PS,'rows');
            for k = unique(kp)'
                % old barycentric coordinates of the new nodes
                lamOld = zeros(size(B,1),3);
                lamOld(:,PS(k,:)) = bary(B);
                [~,idx] = ismembertol(lamOld,bary(B),1e-12,'ByRows',true);
                E(kp==k,:) = E(kp==k,idx);
            end
        end
    end
end
