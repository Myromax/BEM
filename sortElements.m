close all
clear

filename = 'Ball';

mesh = fileParser(filename);

mesh.create_edges;

% for same faces: trivial i=j

% for same edges needs ed2el instead of el2ed, i.e. all elements connected
% to 1 edge
falist = mesh.el;
edlist = mesh.ed;
ed1 = falist(:,[1,2]);
ed2 = falist(:,[2,3]);
ed3 = falist(:,[1,3]);
mesh.ed2el = zeros(size(falist));
[~,mesh.ed2el(:,1)] = ismember(ed1,edlist,'rows');
[~,mesh.ed2el(:,2)] = ismember(ed2,edlist,'rows');
[~,mesh.ed2el(:,3)] = ismember(ed3,edlist,'rows');

% similarly for nodes we need node2el
nodes = 1:mesh.Nco;
[test2,test] = sort(falist(:));

test = mod(test-1,mesh.Nint)+1;