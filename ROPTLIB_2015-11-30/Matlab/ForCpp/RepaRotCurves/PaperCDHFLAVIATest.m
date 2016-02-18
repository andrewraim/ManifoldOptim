function test(C, flag)
    
    randn('state', 1);
    r = floor(1000000 * rand())
    rand('state', r);

    num = 1907;%946;
    tab_f2 = zeros(num, num);
    tab_f4 = zeros(num, num);
    tab_f8 = zeros(num, num);
    tab_f16 = zeros(num, num);
    tab_f32 = zeros(num, num);
    tab_t2 = zeros(num, num);
    tab_t4 = zeros(num, num);
    tab_t8 = zeros(num, num);
    tab_t16 = zeros(num, num);
    tab_t32 = zeros(num, num);
    
    lastnum = num * (num - 1) / 2;
    intervals = [0, round(lastnum / 4), round(lastnum / 2), round(lastnum * 3 / 4), lastnum];
    
    idx = 0;
    for i = 1 : num
        for j = i + 1 : num
            idx = idx + 1;
            if(idx > intervals(flag) && idx <= intervals(flag + 1))
                [i, j]
                C1 = C(:, :, i)';
                C2 = C(:, :, j)';

                randshift = round(rand() * 100);
                C1 = shift_C(C1', randshift)';
                
                C1 = [C1; C1(1, :)];
                C2 = [C2; C2(1, :)];
                [n, d] = size(C1);

                rotated = 1;
                isclosed = 1;
                onlyDP = 1;
                auto = 1;
                [XCDopt, swap1, CDfopts, CDcomtime] = TestElasticCurvesRO(C1, C2, 0, rotated, isclosed, onlyDP, 2, '', auto);
                tab_f2(i, j) = CDfopts(1);
                tab_f4(i, j) = CDfopts(2);
                tab_f8(i, j) = CDfopts(3);
                tab_f16(i, j) = CDfopts(4);
                tab_f32(i, j) = CDfopts(5);
                tab_t2(i, j) = CDcomtime(1);
                tab_t4(i, j) = CDcomtime(2);
                tab_t8(i, j) = CDcomtime(3);
                tab_t16(i, j) = CDcomtime(4);
                tab_t32(i, j) = CDcomtime(5);
            end
        end
    end
    tab_f2 = tab_f2 + tab_f2';
    tab_f4 = tab_f4 + tab_f4';
    tab_f8 = tab_f8 + tab_f8';
    tab_f16 = tab_f16 + tab_f16';
    tab_f32 = tab_f32 + tab_f32';

    tab_t2 = tab_t2 + tab_t2';
    tab_t4 = tab_t4 + tab_t4';
    tab_t8 = tab_t8 + tab_t8';
    tab_t16 = tab_t16 + tab_t16';
    tab_t32 = tab_t32 + tab_t32';    
    dlmwrite(['CurvesFLAVIA_CD1H2f' num2str(flag)], tab_f2);
    dlmwrite(['CurvesFLAVIA_CD1H4f' num2str(flag)], tab_f4);
    dlmwrite(['CurvesFLAVIA_CD1H8f' num2str(flag)], tab_f8);
    dlmwrite(['CurvesFLAVIA_CD1H16f' num2str(flag)], tab_f16);
    dlmwrite(['CurvesFLAVIA_CD1H32f' num2str(flag)], tab_f32);
    dlmwrite(['CurvesFLAVIA_CD1H2t' num2str(flag)], tab_t2);
    dlmwrite(['CurvesFLAVIA_CD1H4t' num2str(flag)], tab_t4);
    dlmwrite(['CurvesFLAVIA_CD1H8t' num2str(flag)], tab_t8);
    dlmwrite(['CurvesFLAVIA_CD1H16t' num2str(flag)], tab_t16);
    dlmwrite(['CurvesFLAVIA_CD1H32t' num2str(flag)], tab_t32);
end

function output = shift_C(C, i)
    output = zeros(size(C));
    output(:, end - i + 1 : end) = C(:, 1 : i);
    output(:, 1 : end - i) = C(:, i + 1 : end);
    
    return;
    output = zeros(size(C));
    output(:, 1 : i) = C(:, end - i + 1 : end);
    output(:, i + 1 : end) = C(:, 1 : end - i);
end
