%% Use this script to recompute the precomputed basis functions
% Surface BEM only needs the 2D reference triangle. Requires the Symbolic
% Math Toolbox. Each section can be run on its own.

s = fullfile(fileparts(mfilename('fullpath')),'+preComp');

%% H1
for deg = 1:3
    fe = oBEM.elements.H1Element(2,deg);
    fe.computeBasis;
    save(fullfile(s,['H1_2D_Order_',num2str(deg),'.mat']),'fe');
end

%% H(curl)
for deg = 0:5
    fe = oBEM.elements.HCurlElement(2,deg);
    fe.computeBasis;
    save(fullfile(s,['HCurl_2D_Order_',num2str(deg),'.mat']),'fe');
end

%% H(div)
for deg = 0:5
    fe = oBEM.elements.HDivElement(2,deg);
    fe.computeBasis;
    save(fullfile(s,['HDiv_2D_Order_',num2str(deg),'.mat']),'fe');
end
