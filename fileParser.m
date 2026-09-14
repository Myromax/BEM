function mesh = fileParser(filename)
%FILEPARSER Summary of this function goes here
%   Detailed explanation goes here

    mesh = ofem_v2.Geometry;

    data = readcell(strcat(filename,'.msh'),"FileType","text",Delimiter=' ');

    for i=1:size(data,1)
        if isa(data{i,1},"char")
            if startsWith(data{i,1},'$Nodes')
                j = i;
                break;
            end
        end
    end
    co = data(j+2:j+1+data{j+1,1},2:4);
    co = cell2mat(co);
    co = reshape(co',3,1,[]);
    mesh.Nco = data{j+1,1};

    for i=j+1+data{j+1,1}:size(data,1)
        if isa(data{i,1},"char")
            if startsWith(data{i,1},'$Elements')
                j = i;
                break;
            end
        end
    end

    el = data(j+2:j+1+data{j+1,1},6:8);
    el = cell2mat(el);
    mesh.Nint = data{j+1,1};

    mesh.co = co;
    mesh.el = el;

    mesh.type = 'tri';

end