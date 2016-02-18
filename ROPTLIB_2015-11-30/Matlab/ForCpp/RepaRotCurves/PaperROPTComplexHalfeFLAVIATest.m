function test(C, flag)
    randn('state', 1);
    r = floor(1000000 * rand())
    rand('state', r);

    num = 946;
    w = 1e-2;
    tab_f2 = zeros(num, num);
    tab_t2 = zeros(num, num);
    tab_ns2 = zeros(num, num);
    tab_lms2 = zeros(num, num);
    
    lastnum = 946 * 945 / 2;
%     intervals = [0, round(lastnum / 4), round(lastnum / 2), round(lastnum * 3 / 4), lastnum];
    intervals = [0, round(lastnum / 2), lastnum];
    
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
                auto = 2;
                onlyDP = 0;
                [XQNopt, swap2, QNfopts, QNcomtime, ns, lms] = TestElasticCurvesRO(C1, C2, w, rotated, isclosed, onlyDP, 4, 'LRBFGS', auto);
                tab_f2(i, j) = QNfopts(1);
                tab_t2(i, j) = QNcomtime(1);
                tab_ns2(i, j) = ns;
                tab_lms2(i, j) = lms;
            end
        end
    end
    tab_f2 = tab_f2 + tab_f2';
    tab_t2 = tab_t2 + tab_t2';
    tab_ns2 = tab_ns2 + tab_ns2';
    tab_lms2 = tab_lms2 + tab_lms2';
    dlmwrite(['CurvesHalfFLAVIA_ROPTf_Complex' num2str(flag)], tab_f2);
    dlmwrite(['CurvesHalfFLAVIA_ROPTt_Complex' num2str(flag)], tab_t2);
    dlmwrite(['CurvesHalfFLAVIA_ROPTns_Complex' num2str(flag)], tab_ns2);
    dlmwrite(['CurvesHalfFLAVIA_ROPTlms_Complex' num2str(flag)], tab_lms2);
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
