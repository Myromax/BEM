function feObj = loadFE(FE)
%LOADFE loads a precomputed finite element from +oBEM/+elements/+preComp
%   fe = oBEM.elements.loadFE('H1_2D_Order_1')
%   Run oBEM.elements.precomputeElements to (re)create the files.
    s = fullfile(fileparts(mfilename('fullpath')),'+preComp');
    S = load(fullfile(s,[FE,'.mat']),'fe');
    feObj = S.fe;
end
