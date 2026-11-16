close all
clear

filename = 'Ball';

mesh = fileParser(filename);

mesh.create_edges;

% for same faces: trivial i=j

% for same edges needs ed2el instead of el2ed, i.e. all elements connected
% to 1 edge
[~,test4] = sort(mesh.el2ed(:)); 

mesh.ed2el = reshape(mod(test4-1,mesh.Nint)+1,2,[])';

% similarly for nodes we need node2el
[nodes,ind] = sort(mesh.el(:));

tris = mod(ind-1,mesh.Nint)+1;

[cnt,~] = histcounts(nodes,mesh.Nco);
arr = [];

for i = 1:mesh.Nco
    if i==1
        arr = nchoosek(tris(1:cnt(i)),2);
        continue
    end
    arr = [arr;nchoosek(tris(1+sum(cnt(1:i-1)):sum(cnt(1:i))),2)];
end

mesh.node2el = sort(arr,2);

% precompute jacobian data

v1 = mesh.co(:,:,mesh.el(:,2))-mesh.co(:,:,mesh.el(:,1));
v2 = mesh.co(:,:,mesh.el(:,3))-mesh.co(:,:,mesh.el(:,1));

n = cross(v1,v2);

detD = vecnorm(n);

Dk = [v1,v2];

c = mesh.co(:,:,mesh.el(:,1));

% Dk = pageinv(Dk);

test = pagemtimes(Dk,[0;1]);