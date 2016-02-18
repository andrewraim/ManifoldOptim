function AnalyzePaperExp6results()
% Plot the figure that shows the relationship of computational time and
% number of points on a curve.
% 
% By Wen Huang

    RQNt = load('PaperExp6RQNt1000.txt');
    DPt = load('PaperExp6DPt1000.txt');
    num = length(RQNt);
    X = 50 : 10 : 300;
    XX = [50 : 10 : 400, 450:50:1000];
    figure(1);clf
%     plot(XX, RQNt(1 : length(XX)), 'r');
    loglog(XX, RQNt(1 : length(XX)), 'r');
    hold on
%     plot(X, DPt(1:length(X)), 'b');
    loglog(X, DPt(1:length(X)), 'b');
%     axis tight
    xlim([0, 1000]);
    ylim([0, 10]);
    xlabel('Number of samples (closed curves)');
    ylabel('Time (seconds)');
    legend('LRBFGS', 'CD1H');
%     figure(2);clf
%     set(0,'defaultaxesfontsize',12, ...
%        'defaultaxeslinewidth',0.7, ...
%        'defaultlinelinewidth',.8,'defaultpatchlinewidth',0.8);
%     set(0,'defaultlinemarkersize',10)
%     subplot(1, 2, 1);
%     plot(XX, RQNt(1 : length(XX)), 'r');
%     title('LRBFGS');
%     xlabel('Number of samples (closed curves)');
%     ylabel('Time (seconds)');
%     subplot(1, 2, 2);
% %     figure(3);clf
%     plot(X, DPt(1 : length(X)), 'b');
%     title('CR1');
%     xlabel('Number of samples (closed curves)');
%     ylabel('Time (seconds)');
end
