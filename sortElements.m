close all
clear

filename = 'Ball';

mesh = fileParser(filename);

mesh.create_edges;

% for same faces: trivial i=j

% for same edges needs ed2el instead of el2ed, i.e. all elements connected
% to 1 edge. Assumes a closed mesh: every edge belongs to exactly 2 elements.
% (ofem_v2.Geometry has no ed2el/node2el properties, so these are locals.)
[~,idx] = sort(mesh.el2ed(:));
ed2el = reshape(mod(idx-1,mesh.Nint)+1,2,[])';
ed2el = sort(ed2el,2);

% similarly for nodes we need node2el: all pairs of elements sharing a node
[~,ind] = sort(mesh.el(:));
tris = mod(ind-1,mesh.Nint)+1;

cnt   = accumarray(mesh.el(:),1,[mesh.Nco 1]);
last  = cumsum(cnt);
first = last-cnt+1;

pairs = cell(mesh.Nco,1);
for i = 1:mesh.Nco
    t = tris(first(i):last(i));
    if numel(t) > 1
        pairs{i} = nchoosek(t,2);
    end
end

% edge neighbours share two nodes -> remove duplicates and edge pairs,
% leaving only pairs that share exactly one vertex
node2el = unique(sort(vertcat(pairs{:}),2),'rows');
node2el = setdiff(node2el,ed2el,'rows');

% all remaining element pairs (i<j) share no node
disj = setdiff(nchoosek(1:mesh.Nint,2),[ed2el;node2el],'rows');

% precompute jacobian data

v1 = mesh.co(:,:,mesh.el(:,2))-mesh.co(:,:,mesh.el(:,1));
v2 = mesh.co(:,:,mesh.el(:,3))-mesh.co(:,:,mesh.el(:,1));

n = cross(v1,v2);

detD = vecnorm(n);      % 1x1xNint, surface Jacobian (2*area)

Dk = [v1,v2];           % 3x2xNint

c = mesh.co(:,:,mesh.el(:,1));
