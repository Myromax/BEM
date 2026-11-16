%% Use this script to recompute the precomputed basis functions
% Surface BEM only needs the 2D reference triangle. Requires the Symbolic
% Math Toolbox.

s = fullfile(fileparts(mfilename('fullpath')),'+preComp');

for deg = 1:3
    fe = oBEM.elements.H1Element(2,deg);
    fe.computeBasis;
    save(fullfile(s,['H1_2D_Order_',num2str(deg),'.mat']),'fe');
end
