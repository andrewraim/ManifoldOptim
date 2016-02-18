
% Plot histograms of computational time of FLAVIA and MPEG7.
% and the computational time per initial condition for both data sets.
% 
% By Wen Huang


figure(1);clf
    set(0,'defaultaxesfontsize',14, ...
       'defaultaxeslinewidth',0.7, ...
       'defaultlinelinewidth',.8,'defaultpatchlinewidth',0.8);
    set(0,'defaultlinemarkersize',10)
    tab = load('PaperExp7ExtrIntr.txt');
    figure(1);
    Y = tab(:, 2) ./ tab(:, 1);
    hist(Y);
%     [nums, centers] = hist(Y, 0.01 : 0.02 : 0.6);
%     ybs = 60; ybe = 850;
%     size(nums)
%     BarPlotBreak(centers, nums, ybs, ybe, 'Patch');
%     xlim([0, 0.6]);
    
    title('Histogram of the ratio of d_{l_n^c} and d_{l_n^o}');
    ylabel('number');
    xlabel('d_{l_n^c} / d_{l_n^o}');
