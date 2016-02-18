function ExtrVSIntr(CM, CF)
    r = rand();
    r = floor(r * 1000000000)
    r = 1
    rand('state', r);
    randn('state', r);
    
    num = 1000;
    tab = zeros(num, 2);
    for i = 1 : num
        idx1 = floor(rand() * (1400 + 1907)) + 1;
        if(idx1 <= 1400)
            C1 = CM(:, :, idx1);
        else
            C1 = CF(:, :, idx1 - 1400);
        end
        idx2 = floor(rand() * (1400 + 1907)) + 1;
        if(idx2 <= 1400)
            C2 = CM(:, :, idx2);
        else
            C2 = CF(:, :, idx2 - 1400);
        end
        [idx1, idx2]
        [extrdist, intrdist] = GeodesicPreshapeSpace(C1, C2, 0);
        tab(i, 1) = extrdist;
        tab(i, 2) = intrdist;
    end
    dlmwrite('PaperExp7ExtrIntr.txt', tab);
end
