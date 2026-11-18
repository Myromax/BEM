classdef Geometry < handle
    %Geometry stores the data of the mesh. (eg. coordinates, parts etc)
    %   Copy of ofem_v2.Geometry (oFEM 8ae1638), extended for surface
    %   meshes: load_surface_msh and create_adjacency.

    properties (SetAccess=public)
        % dimension of the space described by the mesh
        dim;

        % ofem.matrixarray of size(co,3) length containing the coordinates
        % of the mesh
        co; 
        
        % Nco is the number of nodes in the loaded mesh. This number is not
        % changed by operations implicitly extending the co
        % ofem.matrixarray.
        Nco;
        
        % ed is a matrix size(ed,2)=2 containing the edge to nodes mapping.
        % More precisely, each row contains the ids of the two nodes that
        % represent the respective edge. The ids are sorted in ascending
        % order.
        ed;
        
        % el2ed is a matrix (size(el,1),x) containing the element to edge 
        % mapping. The vlaue of x is depending on the used element type.
        % (e.g. for triangle x = 3, for tetrahedron x = 6).
        % More precisely, each row contains the ids of the edges that
        % belong to the element. The element id is equal to the row id.
		el2ed;
        
        % Ned is the number of edges in the loaded mesh
		Ned;
        
        % refTet switches between one of two reference tetrahedra for the
        % edge-based elements. due to the rotational invariance of edge
        % elements, two reference tetrahedra have to be used
        refTet;
		
        % fa is a matrix containing the face to nodes mapping.
        % More precisely, each row contains the ids of the nodes that
        % represent the respective face. The ids are sorted in ascending
        % order.		
        fa;
        
        % el2fa is a matrix (size(el,1),y) containing the element to face 
        % mapping. The vlaue of y is depending on the used element type.
        % (e.g. for triangle y = 1, for tetrahedron y = 4).
        % More precisely, each row contains the ids of the faces that
        % belong to the element. The element id is equal to the row id.
		el2fa;
        
        % Nfa is the number of faces within the loaded mesh.
		Nfa;
		
        % fa2ed is a matrix (Nfa,z) containing the element to edge 
        % mapping. The vlaue of z is depending on the used element type
        % (e.g. for triangle and tetrahedron z = 3).
        % More precisely, each row contains the ids of the edges that
        % belong a face. The face id is equal to the row id.
		fa2ed;
        
        % Nint is the number of elements within the loaded mesh.
		Nint;
        
        % el is a matrix with dim+1=size(el,2) containing the
        % element to coordinates mapping. More precisely, each row contains
        % the indices into the co matrix representing the coordinates of
        % its vertices.
        el;
        
        % parts is a cell array with 3=size(parts,1) containing in each
        % column the name of the element set, the index into the material
        % data mat describing the material the element set is build from
        % and a vector of indices into el describing which elements
        % the element set is created from.
        parts;

        % bd is a cell array with 2=size(bd,1) containing in each column
        % the name of the set and a cell array. For dim==2 this cell array
        % is 2x3 and for dim==3 it is 2x4. In any case the first row
        % contains the names of the subset. The second row contains vectors
        % of indices of elements, i.e., indices into el. For dim==2
        % the boundary bd{2,1} is 'The boundary created taking the first
        % edge of the elements with indices bd{2,1}{2,1}, following the 
        % second edge of the elements with indices bd{2,1}{2,2} and the
        % third  edge of the elements with indices bd{2,1}{2,3}'.
        % The procedure is analogous for dim==2, however, a tetrahedron is
        % build up from 4 faces.
        bd;
		
		% roi is a cell array similar to bd
		% here regions of interest are stored
		roi;
        
        % type is the shape of the used elements (e.g. for triangles "tri",
        % for tetrahedron "tet").
        type; 

        % filetype is the file extension of the loaded mesh (e.g. for ABAQUS "inp", 
        % for GMSH "msh".
        filetype;
        
        %Jacobian Data
        DinvT;
        detD;
        Dk;
        
        % mat is a cell array containing the materials the meshed model is
        % build up from. Each entry in the array is a structure with a
        % field name containing the name of the material. Dependent on the
        % material there can be additional fields, all uppercase with
        % whitespaces replaced by underscores, containing the desired
        % property as, e.g., DENSITY. parts{2,:} containg the indices
        % into mat.
        mat;

        % ed2el is a matrix (Ned,2) containing the edge to element mapping
        % of a closed surface mesh. Row k holds the ids of the two
        % elements sharing edge k, sorted in ascending order.
        ed2el;

        % node2el is a matrix (x,2) containing all pairs of elements that
        % share exactly one node. Each row is sorted in ascending order.
        node2el;

        % disj is a matrix (x,2) containing all pairs of elements that
        % share no node. Each row is sorted in ascending order.
        disj;

        % elGeo is a matrix (Nint,nN) containing the geometry nodes of
        % every element in gmsh order: the 3 vertices (= el), then the
        % edge and interior nodes of curved elements, see
        % oBEM.tools.lagrangeTriangle. Vertex nodes are numbered 1..Nco,
        % the additional nodes follow in co.
        elGeo;

        % geoOrder is the polynomial order of the element geometry
        % (1: flat triangles, 2: 6-node, 3: 10-node curved triangles).
        geoOrder = 1;

        % elOrient is a vector (Nint,1) of +1/-1: elOrient(e) times
        % dx/du x dx/dv (node order el) points outwards, see orient.
        elOrient;
    end
    %% 
    
    methods
        
        function obj = Geometry()
        end
        
        function setMaterial (obj, partName, material)
            %cell array to set which matrix needs wich parameter
            if isscalar(partName)
                partIndex = partName;
            else
                [~, number_colums] = size(obj.parts);
                for i= 1:number_colums
                   if isequal(obj.parts{1,i}, partName)
                       partIndex = i;
                       break; 
                   end
                end
            end
            obj.parts{2, partIndex} = material;
        end
        
        function setForce(obj, partName, force)
            if isscalar(partName)
                partIndex = partName;
            else
                [~, number_colums] = size(obj.parts);
                for i= 1:number_colums
                   if isequal(obj.parts{1,i}, partName)
                       partIndex = i;
                       break; 
                   end
                end
            end
            obj.parts{4, partIndex} = force;
        end
    
        function reset(obj)
        %RESET reset the mesh to its initial configuration.
  %TODO is it realy to its inital coonfig?      
                obj.co    = [];
                obj.el    = [];
                obj.bd    = [];
                obj.dim   = [];
                obj.parts = [];
                obj.Nco   = [];
                obj.ed = [];
        end
        
        function hypercube(obj,x0,varargin)
        %hypercube creates a hypercube
        %
        %  hypercube(x0) creates a unit hypercube with lower-left corner at
        %  x0. The dimension of the embedding space is numel(x0).
        %
        %  hypercube(x0,extent) additionally sets the extent of the
        %  hypercube. extent can either be a scalar, in which case the
        %  hypercube has all lengths equal, or must match the dimension of
        %  x0.
        %
        %  In 2D, the mesh consists of two triangles, in 3D it consists of
        %  6 tetrahedra.
        %
        %  hypercube(x0,extent,symmetric) additionally requests to create
        %  a symmetric triangulation, i.e., the created hypercube has an
        %  additional node in the center of gravity. Works for 2D only for
        %  now.
        %
        
            p=inputParser;
            addRequired(p,'x0',@(x) validateattributes(x,{'numeric'},{'nonempty','real','vector'}));
            addOptional(p,'extent',1,@(x) validateattributes(x,{'numeric'},{'nonempty','real','vector'}));
            addOptional(p,'symmetric',false,@(x) validateattributes(x,{'logical'},{'nonempty','scalar'}));
            parse(p,x0,varargin{:});

            extent    = p.Results.extent;
            symmetric = p.Results.symmetric;

            if any(extent<=0)
                error('ofem:mesh:create:argchk','The extent must be positive');
            end

            if numel(extent)==1
                extent=repmat(extent,numel(x0),1);
            else
                if numel(x0)~=numel(extent)
                    error('ofem:mesh:create:argchk','numel(extent) must match numel(x0) or be scalar');
                end
            end

            LL=x0;
            UR=x0+extent;

            obj.reset();

            obj.dim = numel(LL);
            
            switch obj.dim
                case 1
                    % coordinates
                    obj.Nco = 2;
                    obj.co = [LL(1); UR(1)];

                    % elements
                    obj.el = [ 1,2 ];                    

                    % element type
                    obj.type = 'edge';
                    
                    % sidesets
                    obj.bd = {'boundary';{'boundary_P1','boundary_P2'; 1,1}};
                    
                case 2
                    if ~symmetric
                        % coordinates
                        obj.Nco = 4;
                        obj.co  = [         ...
                            [LL(1), LL(2)]; ...
                            [UR(1), LL(2)]; ...
                            [UR(1), UR(2)]; ...
                            [LL(1), UR(2)]  ...
                            ];
                        
                        % elements
                        obj.el = [ ...
                            1,2,4; ...
                            2,3,4  ...
                            ];
                        
                        % element type
                        obj.type = 'tri';
                        
                        % sidesets
                        obj.bd = {'boundary';{'boundary_E1','boundary_E2','boundary_E3'; [1;2],2,1}};
                    else
                        % coordinates
                        MM=0.5*(LL+UR);
                        obj.Nco = 5;
                        obj.co  = [         ...
                            [LL(1), LL(2)]; ...
                            [UR(1), LL(2)]; ...
                            [UR(1), UR(2)]; ...
                            [LL(1), UR(2)]; ...
                            [MM(1), MM(2)]; ...
                            ];

                        % elements
                        obj.el = [ ...
                            1,2,5; ...
                            2,3,5; ...
                            3,4,5; ...
                            4,1,5; ...
                            ];                    

                        % element type
                        obj.type = 'tri';

                        % sidesets
                        obj.bd = {'boundary';{'boundary_E1','boundary_E2','boundary_E3'; [1;2;3;4],[],[]}};
                    end
                    
                case 3
                    % coordinates
                    obj.Nco = 8;
                    obj.co  = [        ...
                        [LL(1), LL(2), LL(3)]; ...
                        [UR(1), LL(2), LL(3)]; ...
                        [UR(1), UR(2), LL(3)]; ...
                        [LL(1), UR(2), LL(3)]; ...
                        [LL(1), LL(2), UR(3)]; ...
                        [UR(1), LL(2), UR(3)]; ...
                        [UR(1), UR(2), UR(3)]; ...
                        [LL(1), UR(2), UR(3)]; ...
                        ];
                    
                    % elements
                    obj.el = [ ...
                        1,2,3,7; ...
                        1,3,4,7; ...
                        1,2,7,6; ...
                        5,1,8,7; ...
                        1,4,8,7; ...
                        5,1,7,6; ...
                        ];
                    
                    % element type
                    obj.type = 'tet';

                    % sidesets
                    % S1: 1, 2, 3
                    % S2: 1, 2, 4
                    % S3: 2, 3, 4
                    % S4: 1, 3, 4
                    obj.bd = {'boundary';{'boundary_S1','boundary_S2','boundary_S3','boundary_S4'; [1;2;4;5],[3;6],[1;2;3;5],[4;6]}};
                    
                otherwise
                    error('ofem:mesh:InvalidMesh',...
                          'hypercube requested for dim>3');
            end

            obj.co = oBEM.tools.matrixarray(permute(obj.co,[2,3,1]));

            % parts
            obj.parts = {'hypercube';1;(1:size(obj.el,1))'};

            % materials
            obj.mat{1}.name = 'air';
            obj.mat{1}.ELASTIC = [0;0];
            obj.mat{1}.DENSITY = 0.001;
            obj.mat{1}.CONDUCTIVITY = 0;
            obj.mat{1}.SPECIFIC_HEAT = 1.012;
        end
        
        function uniform_refine(obj)
        %uniform_refine uniformly refines the mesh
        %
            
            if isempty(obj.type)
                error('ofem:mesh:InvalidMesh','ofem.mesh needs to hold a valid triangulation');
            end

            [obj.co,elem] = obj.create_midpoints();

            obj.Nco = size(obj.co,3);

            Nel = size(obj.el,1);

            switch obj.type
                case 'edge'
                    %% edge
                    % update elements
                    obj.el = [         ...
                        elem(:,[1,3]); ...
                        elem(:,[3,2])  ...
                        ];

                    % update parts
                    obj.parts(3,:)=cellfun(@(x) [x;x+Nel],obj.parts(3,:),'UniformOutput',false);

                    % update boundaries
                    for i=1:numel(obj.bd(2,:))
                        obj.bd{2,i}{2,2}=obj.bd{2,i}{2,2}+Nel;
                    end

                case 'tri'
                    %% triangle
                    % update elements
                    obj.el = [ ...
                        elem(:,[1,4,6]); ...
                        elem(:,[4,2,5]); ...
                        elem(:,[6,5,3]); ...
                        elem(:,[4,5,6])  ...
                        ];

                    % update parts
                    obj.parts(3,:)=cellfun(@(x) [x;x+Nel;x+2*Nel;x+3*Nel],obj.parts(3,:),'UniformOutput',false);

                    % update boundaries
                    for i=1:numel(obj.bd(2,:))
                        obj.bd{2,i}{2,1}=[obj.bd{2,i}{2,1}      ; obj.bd{2,i}{2,1}+  Nel];
                        obj.bd{2,i}{2,2}=[obj.bd{2,i}{2,2}+  Nel; obj.bd{2,i}{2,2}+2*Nel];
                        obj.bd{2,i}{2,3}=[obj.bd{2,i}{2,3}+2*Nel; obj.bd{2,i}{2,3}      ];
                    end

                case 'quad'
                    %% quadrilateral
                    error('ofem:mesh:NotImplemented',...
                          'Quadrilateral meshes not supported so far!');

                case 'tet'
                    %% tetrahedron
                    %update elements
                    obj.el = [ ...
                        elem(:,[1,5, 6, 7]); ...
                        elem(:,[5,2, 8, 9]); ...
                        elem(:,[6,8, 3,10]); ...
                        elem(:,[7,9,10, 4]); ...
                        elem(:,[7,5, 6, 9]); ...
                        elem(:,[5,8, 6,10]); ...
                        elem(:,[6,8,10, 9]); ...
                        elem(:,[7,9, 6,10]); ...
                        ];

                    % update parts
                    obj.parts(3,:)=cellfun(@(x) [x;x+Nel;x+2*Nel;x+3*Nel;x+4*Nel;x+5*Nel;x+6*Nel;x+7*Nel],obj.parts(3,:),'UniformOutput',false);

                    % update boundaries
                    % S1: 1, 2, 3
                    % S2: 1, 2, 4
                    % S3: 2, 3, 4
                    % S4: 1, 3, 4
                    for i=1:numel(obj.bd(2,:))
                        obj.bd{2,i}{2,1}=[obj.bd{2,i}{2,1}      ; obj.bd{2,i}{2,1}+1*Nel; obj.bd{2,i}{2,1}+2*Nel; obj.bd{2,i}{2,1}+5*Nel];
                        obj.bd{2,i}{2,2}=[obj.bd{2,i}{2,2}      ; obj.bd{2,i}{2,2}+1*Nel; obj.bd{2,i}{2,2}+3*Nel; obj.bd{2,i}{2,2}+4*Nel];
                        obj.bd{2,i}{2,3}=[obj.bd{2,i}{2,3}+1*Nel; obj.bd{2,i}{2,3}+2*Nel; obj.bd{2,i}{2,3}+3*Nel; obj.bd{2,i}{2,3}+6*Nel];
                        obj.bd{2,i}{2,4}=[obj.bd{2,i}{2,4}      ; obj.bd{2,i}{2,4}+2*Nel; obj.bd{2,i}{2,4}+3*Nel; obj.bd{2,i}{2,4}+7*Nel];
                    end

                case 'hex'
                    %% hexahedron
                    error('ofem:mesh:NotImplemented',...
                          'Hexahedral meshes not supported so far!');

                otherwise
                    error('ofem:mesh:Unspecified',...
                          'Unspecified error found');
            end

        end

        function load_from_msh(obj,msh_file_name)
            %LOAD_FROM_MSH loads mesh data from a .msh file
            [filepath,filename,fileext] = fileparts(msh_file_name);
            if fileext==""
                msh_file_name = fullfile(char(filepath),char(strcat(filename,".msh")));
            end
            if filepath==""
                msh_file_name = fullfile(pwd,char(msh_file_name));
            end
            
            % check if msh file exists
            if ~exist(msh_file_name,'file') % for whatever reason this fails on the cluster
                error('ofem:mesh:FileNotFound','msh-file "%s" not found.\n',msh_file_name);
            end
            
            tic
            msh=msh_read_file(msh_file_name);
            obj.filetype = 'msh';
            info.time.file_read=toc;
            
            % msh is a 2x3 cell array
            % {2,1} contains the physicalnames defined in gmsh
            % {2,2} contains the coordinates
            % {2,3} contains the elements
            
            if(isempty(msh{2,3}{2,3}))
                msh{2,2}{2,1}(:,3) = [];
                obj.co = reshape(msh{2,2}{2,1}',2,1,[]);
                obj.dim = 2;
                obj.type = 'tri';
                obj.el = msh{2,3}{2,2}(:,2:4);
            else
                obj.co = reshape(msh{2,2}{2,1}',3,1,[]);
                obj.dim = 3;
                obj.type = 'tet';
                obj.el = msh{2,3}{2,3}(:,2:5);
            end
            obj.Nco = size(obj.co,3);
			obj.Nint = size(obj.el,1);
%             obj.el = unique(obj.el(),'rows','legacy');
            
            part = 1;
            bd = 1;
			roi = 1;
            Idx = 1:size(obj.el,1);
            for i=1:size(msh{2,1},2)
                if startsWith(msh{2,1}{1,i},'M:')
                    obj.parts{1,part} = msh{2,1}{1,i}(3:end);                
                    if obj.dim == 2
                        obj.parts{3,part} = Idx(msh{2,3}{2,2}(:,1)==msh{2,1}{2,i});
                        obj.parts{2,part} = 1; %Material extension
                    end
                    if obj.dim == 3
                        obj.parts{3,part} = Idx(msh{2,3}{2,3}(:,1)==msh{2,1}{2,i});
                        obj.parts{2,part} = 1; %Material extension
                    end
                    part = part+1;
                end
                if startsWith(msh{2,1}{1,i},'BD:')
                    obj.bd{1,bd} = msh{2,1}{1,i}(4:end);                   
                    if obj.dim == 2
                        obj.bd{2,bd} = msh{2,3}{2,1}(msh{2,3}{2,1}(:,1)==msh{2,1}{2,i},2:end);
                    end
                    if obj.dim == 3
                        obj.bd{2,bd} = msh{2,3}{2,2}(msh{2,3}{2,2}(:,1)==msh{2,1}{2,i},2:end);
                    end
                    bd = bd+1;
				end
				if startsWith(msh{2,1}{1,i},'ROI:')
                    obj.roi{1,roi} = msh{2,1}{1,i}(5:end);
                    obj.roi{2,roi} = msh{2,3}{2,2}(msh{2,3}{2,2}(:,1)==msh{2,1}{2,i},2:end);
                    roi = roi+1;
				end
				if startsWith(msh{2,1}{1,i},'ROI1:')
                    obj.roi{1,roi} = msh{2,1}{1,i}(6:end);
                    obj.roi{2,roi} = msh{2,3}{2,1}(msh{2,3}{2,1}(:,1)==msh{2,1}{2,i},2:end);
                    roi = roi+1;
				end
				if startsWith(msh{2,1}{1,i},'ROI2:')
					obj.roi{1,roi} = msh{2,1}{1,i}(6:end);
                    obj.roi{2,roi} = msh{2,3}{2,2}(msh{2,3}{2,2}(:,1)==msh{2,1}{2,i},2:end);
                    roi = roi+1;
                end
                
            end
            obj.prepare_mesh;
        end
        
        function info=load_from_inp(obj,inp_file_name)
        % LOAD_FROM_INP(inp_file_name) loads the inp-file specified by
        % inp_file_name into the oBEM.Geometry class.
        %

            % check if extension was specified
            [filepath,filename,fileext] = fileparts(inp_file_name);
            if isempty(fileext)
                inp_file_name = fullfile(filepath,strcat(filename,'.inp'));
            end
            if isempty(filepath)
                inp_file_name = fullfile(pwd,inp_file_name);
            end

            % check if inp file exists
            if ~exist(inp_file_name,'file') % for whatever reason this fails on the cluster
                error('ofem:mesh:FileNotFound','inp-file "%s" not found.\n',inp_file_name);
            end

            tic
            inp=inp_read_file(inp_file_name);
            obj.filetype = 'inp';
            info.time.file_read=toc;

            % inp is a cell array of the following structure
            % inp{:,1}: coordinates
            % inp{:,2}: elements
            % inp{:,3}: nodesets
            % inp{:,4}: sidesets
            % inp{:,5}: properties
            % inp{:,6}: materials

            tic

            %% coordinates
            % size(obj.co)=[Nd,1,Nco], always column vectors
            obj.co  = permute(inp{2,1}{2,1},[2,3,1]);
            obj.Nco = size(obj.co,3);
            obj.dim = size(obj.co,1);

            %% elements
            elaux  = inp{2,2};
            %% parts
            Nparts    = numel(elaux(1,:));
            Nelems =0;
            % ids       =cell(1,Nparts);
            obj.parts = cell(3,Nparts);
            obj.parts(1,:) = elaux(1,:);
            
            
            for i =1:Nparts
               % ids            = elaux{2,i}(:,1);
                obj.el(elaux{2,i}(:,1),:)  = elaux{2,i}(:,2:end);
                obj.parts{3,i} = elaux{2,i}(:,1);
                Nelems         = Nelems + size(elaux{2,i},1);
            end
            
%             
%             obj.parts = cell(3,Nparts);
% 
%             set name
%             obj.parts(1,:) = elaux(1,:);
%             and indices
%             max_idx=0;
%             for i=1:Nparts
%                 Nel            = size(elaux{2,i},1);
%                 obj.parts{3,i} = max_idx+(1:Nel)';
%                 max_idx        = max_idx+Nel;
%             end
            clear elaux; % ids;

            %% element type
            nodes_per_elem=size(obj.el,2);
            switch obj.dim
                case 1
                    if nodes_per_elem~=2
                        error('ofem:mesh:InvalidMesh',...
                              'In 1D the elements are expected to contain two nodes, but %d nodes were found.',...
                              nodes_per_elem);
                    end
                    obj.type = 'line';

                case 2
                    switch nodes_per_elem
                        case 3
                            obj.type = 'tri';
                        case 4
                            obj.type = 'quad';
                        otherwise
                            error('ofem:mesh:InvalidMesh',...
                              'In 2D the elements are expected to contain three of four nodes, but %d nodes were found.',...
                              nodes_per_elem);
                    end

                case 3
                    switch nodes_per_elem
                        case 4
                            obj.type = 'tet';
                        case 8
                            obj.type = 'hex';
                        otherwise
                            error('ofem:mesh:InvalidMesh',...
                              'In 3D the elements are expected to contain four of eight nodes, but %d nodes were found.',...
                              nodes_per_elem);
                    end
            end

            % post-processing
%             obj.jacobiandata;
            obj.create_edges;
            obj.create_faces;
            obj.connectFa2Ed;
% 			obj.prepare_mesh;
            
            %% nodesets
%             bd_ns_name=inp{2,3};

            %% sidesets
            obj.bd=inp{2,4};
           
            % compute the edges for the specified boundary
            for idx = 1:size(inp{2,4},2)
                ss    = obj.bd(2,idx);
                Nss   = size(ss,2);
                eID   = cell(Nss,1);
                switch obj.filetype
                    case 'inp'
                        switch obj.type
                            
                            case 'tri'
                                for i=1:Nss
%                                         eID{i}=unique([obj.el(ss{1,i}{2,1},[1,2]); ...
%                                                        obj.el(ss{1,i}{2,2},[2,3]);...
%                                                        obj.el(ss{1,i}{2,3},[3,1])],'stable');

                                            eID{i}=[obj.el(ss{1,i}{2,1},[1,2]); ...
                                                       obj.el(ss{1,i}{2,2},[2,3]);...
                                                       obj.el(ss{1,i}{2,3},[3,1])];
                                end
                                
                                obj.bd{2,idx} = eID{:};
                        
                            case 'tet'
                                for i=1:Nss
%                                     eID{i} = unique([obj.el2ed(ss{1,i}{2,1},[1,2,4]);...
%                                                   obj.el2ed(ss{1,i}{2,2},[1,3,5]);...
%                                                   obj.el2ed(ss{1,i}{2,3},[4,5,6]);...
%                                                   obj.el2ed(ss{1,i}{2,4},[2,3,6])]);

                                    eID{i} = [obj.el2ed(ss{1,i}{2,1},[1,2,4]);...
                                                  obj.el2ed(ss{1,i}{2,2},[1,3,5]);...
                                                  obj.el2ed(ss{1,i}{2,3},[4,5,6]);...
                                                  obj.el2ed(ss{1,i}{2,4},[2,3,6])];
                                              
                                    


                                end
                                
                                [~,fID] = ismember(sort(eID{:},2),sort(obj.fa2ed,2),'rows');
                                        obj.bd{2,idx} = obj.fa(fID,:);
                            otherwise
                                error('ofem:mesh:dirichletEdges',...
                                      'Only Tetrahedron implemented so far!')
                        end
                    case 'msh'
                        ss    = ss{1};
                        switch obj.type
                            case 'tet'
                                %ss = unique(sort(ss,2),'rows','legacy');
                                ss = [ss(:,2),ss(:,1);ss(:,3),ss(:,2);ss(:,1),ss(:,3)];
                                [~,idx] = ismember(ss,obj.ed,'rows');
                                idx(idx==0) = [];
                                eID{1} = idx;

                            otherwise
                                error('ofem:mesh:dirichletEdges',...
                                      'Only Tetrahedron implemented so far!')
                        end
                    otherwise
                        error('ofem:mesh:dirichletEdges',...
                              'Something went horribly wrong!');
                end
       
%                 obj.bd{2,idx} = eID{:};
                
            end
            

            %% materials
            mataux=inp{2,6};
            if isempty(mataux)
              % if no material present => set air as default material
              obj.mat{1}.name = 'air';
              obj.mat{1}.ELASTIC = [0;0];
              obj.mat{1}.DENSITY = 0.001;
              obj.mat{1}.CONDUCTIVITY = 0;
              obj.mat{1}.SPECIFIC_HEAT = 1.012;

              for i=1:Nparts
                obj.parts{2,i}=1;
              end
            else
              % else read materials
              Nmat=size(mataux,2);
              obj.mat=cell(1,Nmat);
              
              for i=1:Nmat
                obj.mat{i}.name=mataux{1,i};
                Nmatpar=numel(mataux{2,i}(1,:));
                for j=1:Nmatpar
                  obj.mat{i}.(strrep(mataux{2,i}{1,j},' ','_'))=mataux{2,i}{2,j};
                end
                
              end
              clear mataux;
              
              % and associate them with the element sets
              props=inp{2,5};
              Nprops=numel(props(1,:));
              
              matnames = cellfun(@(c) c.name,obj.mat,'UniformOutput',0);
              elnames  = obj.parts(1,:);
              
              for i=1:Nprops
                elidx  = strcmp(props{2,i}{1},elnames );
                matidx = find(strcmp(props{2,i}{2},matnames));
                
                obj.parts{2,elidx}=matidx;
              end
            end
            
            info.time.post_proccess=toc;

            obj.Nint = size(obj.el,1);
            
			obj.prepare_mesh;

            clear inp;
            
            
            
		end

		function prepare_mesh(obj)
			obj.reorderAC;
			obj.create_edges;
			if obj.dim==3
				obj.create_faces;
				obj.connectFa2Ed;
			end
			obj.jacobiandata;
		end
        
        function export_UCD(obj,folder_name,file_name,meta,varargin)
        %EXPORT_UCD exports solution to inp file.
        %
        % EXPORT_UCD(file_name,meta) exports a solution given by meta to a
        % inp file given by file_name. meta is explained below.
        %
        % EXPORT_UCD(file_name,meta1,meta2,...) exports several solutions.
        %
        % meta is a cell array numel(meta)==3, where meta{2} is the desired
        % function to be exported and must be known for every mesh node.
        % Note that ,e.g., for P2 elements the function must be known on
        % every additional node. meta{2} is not allowed to be sparse.
        % meta{1} is a string containing the name of the function to be
        % exported and meta{3} is a string containinig the name of the unit
        % associated to the function values.
        %
        % The exported inp file uses the UCD format, thus can be loaded,
        % e.g., in ParaView.
        %

            % create output file________________________________________________
            if ~exist(folder_name,'dir')
                warning('ofem:mesh:FolderNotExistent',...
                        'The given folder is not existent, still I''ll create it.');
                mkdir(folder_name);
            end

            [pathstr,file_name,ext]=fileparts(file_name);
            if ~isempty(pathstr) % user requested current working directory
                warning('ofem:mesh:InvalidArgument',...
                        'file_name contains a path. I''ll ignore it');
            end
          
            if isempty(ext)
                ext='.inp';
            end
            file_name=fullfile(folder_name,[file_name,ext]);


            % basic computations________________________________________________
            Nf   = nargin-3         ; % number of functions
            Nc   = size(obj.el,1)   ; % number of cells
            Nn   = obj.Nco          ; % number of nodes
%             Nn  = size(obj.co,1);
            Nm   = size(obj.parts,2); % number of materials

            % 
            name{1} = 0;
            unit{1} = 0;
            Nfd  = 0;
            nameC{1} = 0;
            unitC{1} = 0;
            NfdC  = 0;
            solC = [];
            sol = [];
            j = 0;
            k = 0;

            if issparse(meta{2})
                warning('ofem:mesh:InvalidArgument',...
                        'u is not allowed to be sparse. I''ll convert it to full');
            end
            if numel(meta)~=4&&numel(meta)~=3
                error('ofem:mesh:InvalidArgument',...
                      'meta is expected to be a cell array with numel(meta)==4');
            end
            if numel(meta)==3
                name{1} = meta{1};
                sol     = full(meta{2});
                Nfd (1) = size(meta{2},2);
                unit{1} = meta{3};
                j = j+1;
            elseif meta{4} =='Cell'
                nameC{1} = meta{1};
                solC     = full(meta{2});
                NfdC(1)  = size(meta{2},2);
                unitC{1} = meta{3};
                k = k+1;
            end
            

            for i=1:nargin-4
                if issparse(varargin{i}{2})
                error('ofem:mesh:InvalidArgument',...
                      'u is not allowed to be sparse. I''ll convert it to full');
                end
                if numel(varargin{i})~=4&&numel(varargin{i})~=3
                    error('ofem:mesh:InvalidArgument',...
                          'meta is expected to be a cell array with numel(meta)==4');
                end

                if numel(varargin{i})==3
                    name{j+1} = varargin{i}{1};
                    Nfd (j+1) = size(varargin{i}{2},2);
                    unit{j+1} = varargin{i}{3};
                    sol(:,end+(1:Nfd(j+1))) = full(varargin{i}{2});
                    j = j+1;
                elseif varargin{i}{4} == 'Cell'
                    nameC{k+1} = varargin{i}{1};
                    NfdC(k+1)  = size(varargin{i}{2},2);
                    unitC{k+1} = varargin{i}{3};
                    solC(:,end+(1:NfdC(k+1))) = full(varargin{i}{2});
                    k = k+1;
                end

            end


            % begin of export________________________________________________
            tic
            fprintf('Starting data export ... ');
            fileID = fopen(file_name,'w+');

            % UCD format

            % header => #nodes #cells #nodedata #celldata #classdata
            fprintf(fileID,'%d %d %d %d 0 \r\n',Nn, ...
                                               Nc, ...
                                               size(sol,2),...
                                               size(solC,2));

            % nodes => nodeID <x_1> <x_2> <x_3>
            co_virt=zeros(Nn,3);
            co_virt(:,1:obj.dim)=squeeze(obj.co(:,1,1:Nn))';
            fprintf(fileID,'%d %e %e %e\r\n',[1:Nn;co_virt']);

            % cells => cellID matID type <nodeID_1> ... <nodeID_N>
            currID=0;

            % As of now ParaView, or more precisely VTK, does not support
            % reading higher order elements although, at least, second
            % order elements are supported by UCD.
            switch obj.type
                case 'line'
                    formatStr = '%d %d line %d %d\r\n';
                    c2nidx = 1:2;
                case 'tri'
                    formatStr = '%d %d tri %d %d %d\r\n';
                    c2nidx = 1:3;
                case 'tet'
                    formatStr = '%d %d tet %d %d %d %d\r\n';
                    c2nidx = 1:4;
                case 'quad'
                    formatStr = '%d %d quad %d %d %d %d\r\n';
                    c2nidx = 1:4;
                case 'hex'
                    formatStr = '%d %d hex %d %d %d %d %d %d %d %d\r\n';
                    c2nidx = 1:8;
                otherwise
                    error('ofem:mesh:InvalidMesh',...
                          'Unsupported mesh found. Type is %s',obj.type);
            end
        
%             formatStr = ['%d %d ',obj.type,repmat(' %d',1,size(obj.el,2)),'\r\n'];
            
            for i=1:Nm
                partIDs  = obj.parts{3,i};
				partIDs = reshape(partIDs,1,[]);
                NpartIDs = numel(partIDs);
                fprintf(fileID,formatStr,[partIDs; i*ones(1,NpartIDs); obj.el(partIDs,c2nidx)']);
                currID=currID+NpartIDs;
            end

            % write functions________________________________________________
            % header => #func #colsfunc_1 ... #colsfunc_N


            % values => nodeID funcval_1 ... funcval_N
            if Nfd~=0
                fprintf(fileID,'%d ',[size(Nfd,2), Nfd]);
                fprintf(fileID,'\r\n');

                % names, units
                for i=1:size(Nfd,2)
                    fprintf(fileID,'%s, %s\r\n',name{i},unit{i});
                end
                formatStr = ['%d ',repmat(' %e',1,size(sol,2)),'\r\n'];
                fprintf(fileID,formatStr,[1:Nn;sol(1:Nn,:)']);
            end
            
            if NfdC ~=0
                fprintf(fileID,'%d ',[size(NfdC,2), NfdC]);
                fprintf(fileID,'\r\n');

                % names, units
                for i=1:size(NfdC,2)
                    fprintf(fileID,'%s, %s\r\n',nameC{i},unitC{i});
                end
                formatStr = ['%d ',repmat(' %e',1,size(solC,2)),'\r\n'];
                fprintf(fileID,formatStr,[1:Nc;solC(1:Nc,:)']);
            end

            % close file print info and exit________________________________________________
            fclose(fileID);

            t=toc;
            fprintf('done. t=%f s\n',t);
        
        end
        
        function jacobiandata(obj)
        %JACOBIANDATA returns the Jacobians and their determinants
        %
        % [DinvT,detD]=JACOBIANDATA, for a transformation
        % x=\Phi_k(y)=D_ky+n_k
        % from a reference element given in y-coordinates to the global
        % element \Omega_k given in x-coordinates, returns the Jacobians
        % D_k^{-T} and their determinants. DinvT is a matrixarray build up
        % as follows
        %   DinvT(:,:,i) = D_i^{-T}
        % likewise
        %   detD(:,:,i) = det(DinvT(:,:,i))
        %
            switch obj.type
                case 'edge'
                    % edge
                    tmp=obj.co(:,1,obj.el(:,2))-obj.co(:,1,obj.el(:,1));
                    obj.DinvT = pageinv(tmp);
                    obj.detD  = tmp;

                case 'tri'
                    % triangle
                    e12 = obj.co(:,1,obj.el(:,2))-obj.co(:,1,obj.el(:,1));
                    e13 = obj.co(:,1,obj.el(:,3))-obj.co(:,1,obj.el(:,1));
					
					obj.Dk = [e12,e13];

                    obj.detD = pagemtimes(pagemtimes([0,-1;1,0],e12),'transpose',e13,'none');

                    obj.DinvT = pagetranspose(pageinv(obj.Dk));

                case 'quad'
                    % quadrilateral
                    error('ofem:mesh:InvalidMesh',...
                          'Quadrilateral meshes not supported so far!');

                case 'tet'
                    % tetrahedron
                    e12 = obj.co(:,1,obj.el(:,2))-obj.co(:,1,obj.el(:,1));
                    e13 = obj.co(:,1,obj.el(:,3))-obj.co(:,1,obj.el(:,1));
                    e14 = obj.co(:,1,obj.el(:,4))-obj.co(:,1,obj.el(:,1));
                    
                    obj.Dk = [e12,e13,e14];
                    
                    obj.detD = dot(e12,cross(e13,e14,1),1);
                    
                    obj.DinvT = pagetranspose(pageinv(obj.Dk));

                    % test = [ cross(e13,e14,1) , ...
                    %           cross(e14,e12,1) , ...
                    %           cross(e12,e13,1) ]./obj.detD;

                case 'hex'
                    % hexahedron
                    error('ofem:mesh:InvalidMesh',...
                          'Hexahedral meshes not supported so far!');

                otherwise
                    error('ofem:mesh:Unspecified',...
                          'Unspecified error found');
            end
        end
        
		function create_edges(obj)
        %CREATE_EDGES creates edges information and element to edges mapping
        %
            Nt = size(obj.el,1);

            switch obj.type
                case 'edge'
                    %% edge
                    obj.ed        = obj.el;
                    obj.el2ed     = 1:Nt;
                    obj.el2edsign = ones(Nt,1);
                    return;

                case 'tri'
                    %% triangle
                    obj.ed = [obj.el(:,[1 2])'; ...
                              obj.el(:,[1 3])'; ...
                              obj.el(:,[2 3])'];

                case 'quad'
                    %% quadrilateral
                    obj.ed = [obj.el(:,[1 2]); ...
                              obj.el(:,[2 3]); ...
                              obj.el(:,[3 4]); ...
                              obj.el(:,[4 1])];

                case 'tet'
                    %% tetrahedron
                    obj.ed = [obj.el(:,[1 2])'; ...
                              obj.el(:,[1 3])'; ...
                              obj.el(:,[1 4])'; ...
                              obj.el(:,[2 3])'; ...
                              obj.el(:,[2 4])'; ...
                              obj.el(:,[3 4])'];

                case 'hex'
                    %% hexahedron
                    obj.ed = [obj.el(:,[1 2]); ...
                              obj.el(:,[2 3]); ...
                              obj.el(:,[3 4]); ...
                              obj.el(:,[4 1]); ...
                              obj.el(:,[5 6]); ...
                              obj.el(:,[6 7]); ...
                              obj.el(:,[7 8]); ...
                              obj.el(:,[8 5]); ...
                              obj.el(:,[1 5]); ...
                              obj.el(:,[2 6]); ...
                              obj.el(:,[3 7]); ...
                              obj.el(:,[4 8])];

                otherwise
                    error('ofem:mesh:Unspecified',...
                          'Unspecified error found');
            end
            %Nt            = size(obj.ed,1)/2;
            obj.ed        = (reshape(obj.ed,2,[]))';
            obj.ed    = sort(obj.ed,2);
            [obj.ed,~,ic] = unique(obj.ed,'rows','legacy');
            %[obj.ed,J]    = sortrows(obj.ed);
            obj.el2ed     = (reshape(ic,[],Nt))';
            %obj.el2edsign(:,:,:) = 1;
            obj.Ned = size(obj.ed,1);
        end
        
        function create_faces(obj)
        %CREATE_FACES creates faces information and element to faces mapping
        %
            Nt = size(obj.el,1);

            switch obj.type
                case 'edge'
                    %% edge
                    warning('ofem:mesh:Invalid',...
                            'create_faces called but mesh is composed of edges!');
                    return;

                case 'tri'
                    %% triangle
                    obj.fa        = obj.el;
                    obj.el2fa     = (1:Nt)';

                case 'quad'
                    %% quadrilateral
                    obj.fa        = obj.el;
                    obj.el2fa     = 1:Nt;
%                     obj.el2fasign = ones(Nt,1);

                case 'tet'
                    %% tetrahedron
                    % S1: 1, 2, 3
                    % S2: 1, 2, 4
                    % S3: 2, 3, 4
                    % S4: 1, 3, 4 switched 3 and 4 for nedelec
                    % implementation and DOF handling
                    % Right handed system with outer normal
                    obj.fa = [obj.el(:,[1 2 3]); ...
                              obj.el(:,[1 2 4]); ...
                              obj.el(:,[1 3 4]); ...
                              obj.el(:,[2 3 4]);];

                case 'hex'
                    %% hexahedron
                    error('ofem:mesh:InvalidMesh',...
                          'Hexahedral meshes not supported so far!');

                otherwise
                    error('ofem:mesh:Unspecified',...
                          'Unspecified error found');
			end

            obj.fa    = sort(obj.fa,2);
            [obj.fa,~,ic] = unique(obj.fa,'rows','legacy');
            obj.el2fa     = reshape(ic,Nt,[]);
  			obj.Nfa = size(obj.fa,1);
		end
		
		function connectFa2Ed(obj)
			falist = obj.fa;
			edlist = obj.ed;
			ed1 = falist(:,[1,2]);
			ed2 = falist(:,[2,3]);
			ed3 = falist(:,[1,3]);
			obj.fa2ed = zeros(size(falist));
			[~,obj.fa2ed(:,1)] = ismember(ed1,edlist,'rows');
			[~,obj.fa2ed(:,2)] = ismember(ed2,edlist,'rows');
			[~,obj.fa2ed(:,3)] = ismember(ed3,edlist,'rows');
        end
        
        function [co,el]=create_midpoints(obj)
            Nel=numel(obj.el(:,1));
            
            co = obj.co;

            switch obj.type
                case 'edge'
                    %% edge
                    % create new nodes
                    co2 = (obj.co(:,:,obj.el(:,1))+obj.co(:,:,obj.el(:,2)))/2;
                    co2 = permute(co2,[3,1,2]); % coordinate per row
                    
                    % get rid of doubles
                    [co2,~,ib]=unique(co2,'rows','stable');
                    
                    % add new indices
                    Nco2    = size(co2,1);
                    idx2    = obj.Nco+(1:Nco2);
                    
                    % extend nodes
                    co(:,:,end+1:end+Nco2) = permute(co2,[2,3,1]);
                    
                    % append new nodes to elements
                    el=[obj.el, reshape(idx2(ib),Nel,[])];
                    
                case 'tri'
                    %% triangle
                    % create new nodes
                    mpt1 = permute(obj.co(:,:,obj.el(:,1))+obj.co(:,:,obj.el(:,2)),[3,1,2]);
                    mpt2 = permute(obj.co(:,:,obj.el(:,2))+obj.co(:,:,obj.el(:,3)),[3,1,2]);
                    mpt3 = permute(obj.co(:,:,obj.el(:,3))+obj.co(:,:,obj.el(:,1)),[3,1,2]);
                    
                    co2 = [ mpt1;  mpt2;  mpt3 ]/2;
                    
                    % get rid of doubles
                    [co2,~,ib]=unique(co2,'rows','stable');
                    
                    % add new indices
                    Nco2    = size(co2,1);
                    idx2=obj.Nco+(1:Nco2);
                    
                    % extend nodes
                    co(:,:,end+1:end+Nco2) = permute(co2,[2,3,1]);
                    
                    % append new nodes to elements
                    el=[obj.el, reshape(idx2(ib),Nel,[])];
                    
                case 'quad'
                    %% quadrilateral
                    error('ofem:mesh:NotImplemented',...
                          'Quadrilateral meshes not supported so far!');
                    
                case 'tet'
                    %% tetrahedron
                    % create new nodes
                    mpt1 = permute(obj.co(:,:,obj.el(:,1))+obj.co(:,:,obj.el(:,2)),[3,1,2]);
                    mpt2 = permute(obj.co(:,:,obj.el(:,1))+obj.co(:,:,obj.el(:,3)),[3,1,2]);
                    mpt3 = permute(obj.co(:,:,obj.el(:,1))+obj.co(:,:,obj.el(:,4)),[3,1,2]);
                    mpt4 = permute(obj.co(:,:,obj.el(:,2))+obj.co(:,:,obj.el(:,3)),[3,1,2]);
                    mpt5 = permute(obj.co(:,:,obj.el(:,2))+obj.co(:,:,obj.el(:,4)),[3,1,2]);
                    mpt6 = permute(obj.co(:,:,obj.el(:,3))+obj.co(:,:,obj.el(:,4)),[3,1,2]);
                    
                    co2 = [ mpt1; mpt2; mpt3; mpt4; mpt5; mpt6 ]/2;
                    
                    % get rid of doubles
                    [co2,~,ib]=unique(co2,'rows','stable');
                    
                    % add new indices
                    Nco2    = size(co2,1);
                    idx2=obj.Nco+(1:Nco2);
                    
                    % extend nodes
                    co(:,:,end+1:end+Nco2) = permute(co2,[2,3,1]);
                    
                    % append new nodes to elements
                    el=[obj.el, reshape(idx2(ib),Nel,[])];
                    
                case 'hex'
                    %% hexahedron
                    error('ofem:mesh:NotImplemented',...
                          'Hexahedral meshes not supported so far!');
                    
                otherwise
                    error('ofem:mesh:Unspecified',...
                          'Unspecified error found');
            end
        end
        
        function bary = barycentric_coordinates(obj,x,idx)
            % BARYCENTRIC_COORDINATES returns the barycentric coordinates
            % of points with coordinates x located in elements of index
            % idx. x is suposed to be a matrixarray with the same structure
            % as mesh.co. idx is an indexvector containing the element's
            % numbers x is in.
            if isempty(obj.DinvT)
                obj.jacobiandata
            end
            
            bary = obj.DinvT(:,:,idx)'*(x-obj.co(:,1,obj.el(idx,1)));
            bary = [1-sum(bary,1); bary];
            bary = double(permute(bary,[3,1,2]));
        end
        
        function reorderAC(obj)
			if obj.dim == 3
            	[~,a] = min(obj.el,[],2);
            	a1 = a==1;
            	a2 = a==2;
            	a3 = a==3;
            	a4 = a==4;
            	
            	idx = [~a1,a2,a3,a4];
            	idx(:,1:3) = idx(:,1:3)|circshift(idx(:,1:3),1,2);
			else
				idx = logical(ones(size(obj.el,1),obj.dim+1));
			end
            
            while true
                [~,a] = min(obj.el,[],2);
                sLower = a==1;
                
                if sum(~sLower) == 0
                    break
                end
                
                idx(sLower,:) = false;
				obj.el = obj.el';

				tmp = reshape(obj.el(idx'),3,[]);
                
				obj.el(idx') = circshift(tmp,1);
				obj.el = obj.el';
            end
            
			if obj.dim == 3
				idx = logical(ones(size(obj.el,1),4));
			else
				idx = logical(ones(size(obj.el,1),3));
			end
            idx(:,1) = false;
            
			while true
                [~,b] = max(obj.el,[],2);
				if obj.dim == 3
					sUpper = b==4;
				else
					sUpper = b==3;
				end
                if sum(~sUpper) == 0
                    break
                end
                idx(sUpper,:) = false;

				obj.el(idx) = circshift(reshape(obj.el(idx),[],obj.dim),1,2);
                
%                 for i = 1:size(obj.el,1)
%                     obj.el(i,idx(i,:)) = circshift(obj.el(i,idx(i,:)),1,2);
%                 end
			end
            
            obj.refTet = double(obj.el(:,2)>obj.el(:,3))+1;
            
        end
        
        function h=show(obj)
            switch obj.type
             
                case 'tri'
                    % triangle
                    h=trimesh(obj.el,obj.co(1,1,:),obj.co(2,1,:));
             
                case 'tet'
                    % tetrahedron
                    h=tetramesh(obj.el,double(permute(obj.co,[3,1,2])),'FaceAlpha',0.1);
 
                otherwise
                    error('ofem:mesh:show:Unspecified',...
                          'Unspecified error found');
            end
        end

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
            obj.dim = 3;
            obj.type = 'tri';
            obj.filetype = 'msh';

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








