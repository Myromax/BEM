function setupPath()
%SETUPPATH adds the oBEM package and the compiled mesh readers
%(gmsh: msh_read_file, trelis: inp_read_file) for this platform to the path.
%   Rebuild the readers with gmsh/compile.m and trelis/compile.m.
    root = fileparts(mfilename('fullpath'));
    if ispc
        d = 'win';
    elseif ismac
        d = 'mac';
    else
        d = 'unix';
    end
    addpath(root, fullfile(root,'gmsh',d), fullfile(root,'trelis',d));
end
