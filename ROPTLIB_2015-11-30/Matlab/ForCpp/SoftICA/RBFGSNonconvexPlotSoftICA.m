function PlotSoftICA()
num = 1000;
lr = 4;
lb = 4;

N = 128;
RBFGSARMIJO = load(['RBFGSARMIJO' num2str(N)]);
RBFGSWOLFE = load(['RBFGSWOLFE' num2str(N)]);
RBFGSARMIJO = reshape(RBFGSARMIJO, num, lr, 8);
RBFGSWOLFE = reshape(RBFGSWOLFE, num, lb, 8);

N = 128;
LRBFGSARMIJO = load(['LRBFGSARMIJO' num2str(N)]);
LRBFGSWOLFE = load(['LRBFGSWOLFE' num2str(N)]);
LRBFGSARMIJO = reshape(LRBFGSARMIJO, num, lr, 8);
LRBFGSWOLFE = reshape(LRBFGSWOLFE, num, lb, 8);

titles = {'nf', 'ng', 'nV'};
idx = [2, 3, 5]
figure(4);clf
Numinterval = 8;
for i = 1 : 3
    subplot(1, 3, i);
    if(i == 3)
        TAB = [RBFGSARMIJO(:, 4, 5) + RBFGSARMIJO(:, 4, 6), RBFGSWOLFE(:, 4, 5) + RBFGSWOLFE(:, 4, 6)];
    else
        TAB = [RBFGSARMIJO(:, 4, idx(i)), RBFGSWOLFE(:, 4, idx(i))];
    end
    minval = min(min(TAB));
    maxval = max(max(TAB));
    startval = floor(minval / 10) * 10;
    endval = ceil(maxval / 10) * 10;
    interval = (endval - startval) / Numinterval;
    hist(TAB, [startval:interval:endval]);
    xlim([startval - interval/2, endval + interval/2]);
    legend(['A'], ['W']);
    title(titles{i});
    ave = sum(TAB) / num;
    xlabel({['percentage of A > W:' num2str(sum(TAB(:, 1) > TAB(:, 2)) / num)];});
%     xlabel({['average:' num2str(ave(1))];
%         ['average:' num2str(ave(2))];});
end


figure(5);clf
for i = 1 : 3
    subplot(1, 3, i);
    if(i == 3)
        TAB = [LRBFGSARMIJO(:, 4, 5) + LRBFGSARMIJO(:, 4, 6), LRBFGSWOLFE(:, 4, 5) + LRBFGSWOLFE(:, 4, 6)];
    else
        TAB = [LRBFGSARMIJO(:, 4, idx(i)), LRBFGSWOLFE(:, 4, idx(i))];
    end
    minval = min(min(TAB));
    maxval = max(max(TAB));
    startval = floor(minval / 10) * 10;
    endval = ceil(maxval / 10) * 10;
    interval = (endval - startval) / Numinterval;
    hist(TAB, [startval:interval:endval]);
    xlim([startval - interval/2, endval + interval/2]);
    legend(['A'], ['W']);
    title(titles{i});
    ave = sum(TAB) / num;
    xlabel({['percentage of A > W:' num2str(sum(TAB(:, 1) > TAB(:, 2)) / num)];});
%     xlabel({['average:' num2str(ave(1))];
%         ['average:' num2str(ave(2))];});
end

end

