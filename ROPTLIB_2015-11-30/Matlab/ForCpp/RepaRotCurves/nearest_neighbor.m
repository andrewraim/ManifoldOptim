function output = nearest_neighbor_Half(D)
% Compute 1NN of the distance matrix of MPEG-7 data set.
% 
% By Wen Huang
    n = size(D, 1);
    if(n == 1400)
        Lbreaks = 0 : 20 : n;
    else
%         %% for FLAVIA data set. Sepecify curves from a cluster
%         Lbreaks = [ 0    29    60    96   132   160   191   217   246   273   305   330   361   387,...
%          420   450   478   516   547   577   610   640   667   694   726   753   779   805,...
%         832   860   892   918   946 ];
        Lbreaks = [0,59,122,194,267,323,385,437,496,551,616,...
     666,728,780,846,906,962,1039,1101,1162,1228,...
     1288,1343,1398,1463,1517,1569,1622,1677,1734,1798,...
     1851,1907];
    end
%     size(D)
    D = D + diag(ones(n, 1) * inf);
    for j = length(Lbreaks) : length(Lbreaks)
        [minvalues, ind] = min(D(1:Lbreaks(j), 1:Lbreaks(j)));
        T = 0;
        for i = 2 : j
            for k = (Lbreaks(i - 1) + 1) : Lbreaks(i)
%                 if(k == 178)%%---
%                     [k, ind(k)]
%                 end%%---
                if(ind(k) > Lbreaks(i - 1) && ind(k) <= Lbreaks(i))
                    T = T + 1;
                else
%                     [k, ind(k)]
                end
            end
        end
        output = T / Lbreaks(j);
%         output(j) = T / Lbreaks(j);
    end
end
