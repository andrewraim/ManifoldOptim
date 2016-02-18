function Diff_Extracted_points_For_Same_Image_LRBFGS_DP(C)

    fprintf('test for reparametrization of closed curve in elastic shape analysis.. \n');
    r = rand();
    r = floor(r * 1000000000)
    
%     r = 947832536
    r = 1
    rand('state', r);
    randn('state', r);
    
    clusters{1} = 'apple';
    clusters{2} = 'bat';
    clusters{3} = 'beetle';
    clusters{4} = 'bell';
    clusters{5} = 'bird';
    clusters{6} = 'Bone';
    clusters{7} = 'bottle';
    clusters{8} = 'brick';
    clusters{9} = 'butterfly';
    clusters{10} = 'camel';
    clusters{11} = 'car';
    clusters{12} = 'carriage';
    clusters{13} = 'cattle';
    clusters{14} = 'cellular_phone';
    clusters{15} = 'chicken';
    clusters{16} = 'children';
    clusters{17} = 'chopper';
    clusters{18} = 'classic';
    clusters{19} = 'Comma';
    clusters{20} = 'crown';
    clusters{21} = 'cup';
    clusters{22} = 'deer';
    clusters{23} = 'device0';
    clusters{24} = 'device1';
    clusters{25} = 'device2';
    clusters{26} = 'device3';
    clusters{27} = 'device4';
    clusters{28} = 'device5';
    clusters{29} = 'device6';
    clusters{30} = 'device7';
    clusters{31} = 'device8';
    clusters{32} = 'device9';
    clusters{33} = 'dog';
    clusters{34} = 'elephant';
    clusters{35} = 'face';
    clusters{36} = 'fish';
    clusters{37} = 'flatfish';
    clusters{38} = 'fly';
    clusters{39} = 'fork';
    clusters{40} = 'fountain';
    clusters{41} = 'frog';
    clusters{42} = 'Glas';
    clusters{43} = 'guitar';
    clusters{44} = 'hammer';
    clusters{45} = 'hat';
    clusters{46} = 'HCircle';
    clusters{47} = 'Heart';
    clusters{48} = 'horse';
    clusters{49} = 'horseshoe';
    clusters{50} = 'jar';
    clusters{51} = 'key';
    clusters{52} = 'lizzard';
    clusters{53} = 'lmfish';
    clusters{54} = 'Misk';
    clusters{55} = 'octopus';
    clusters{56} = 'pencil';
    clusters{57} = 'personal_car';
    clusters{58} = 'pocket';
    clusters{59} = 'rat';
    clusters{60} = 'ray';
    clusters{61} = 'sea_snake';
    clusters{62} = 'shoe';
    clusters{63} = 'spoon';
    clusters{64} = 'spring';
    clusters{65} = 'stef';
    clusters{66} = 'teddy';
    clusters{67} = 'tree';
    clusters{68} = 'truck';
    clusters{69} = 'turtle';
    clusters{70} = 'watch';

    if(1)
        i = 22;%62;%38;
        j = 4;
%         i = floor(mod(70 * 100000*rand(), 70) + 1)
%         j = floor(rand() * 20 + 1);

        filename = ['../GROPT_C_ElasticShape/DataSets/MPEG7dataset/' clusters{i} '-' num2str(j) '.gif'];
        if(exist(filename, 'file'))
            fprintf('i: %d, j: %d, filename: %s\n', i, j, filename);
        else
            filename = ['MPEG7dataset/' clusters{i} '-' num2str(0) num2str(j) '.gif'];
        end
        A = imread(filename);
        if(i == 59 && j == 9)
            A = 255 - A;
        end

        Alarge = zeros(size(A, 1) + 2, size(A, 2) + 2);
        Alarge(2 : end - 1, 2 : end - 1) = A;
        A = Alarge;
        BW = im2bw(A, graythresh(A));
        [B,L] = bwboundaries(BW,'noholes');
        max_length = 0;
        for k = 1 : length(B)
            if(size(B{k}, 1) > max_length)
                ind = k;
                max_length = size(B{k}, 1);
            end
        end
        if(length(B) ~= 1)
            fprintf('warning: i: %d, j: %d, max_length: %d!\n', i, j, max_length);
        end
        boundary = B{ind};
        boundary = boundary';
        lb = size(boundary, 2)
    else
%     for i = 1001 : 3621
% i = 3424;
        
        i = round(rand() * 2620 + 1001);
        filename = ['../GROPT_C_ElasticShape/DataSets/FLAVIAdataset/' num2str(i) '.jpg'];
        while(~exist(filename, 'file'))
            i = round(rand() * 2620 + 1001);
            filename = ['../GROPT_C_ElasticShape/DataSets/FLAVIAdataset/' num2str(i) '.jpg'];
        end
        fprintf('i: %d, %s, ', i, filename);
        A = imread(filename);
%         AA = A(8:8:1200, 8:8:1600, :);
%         I = 255 - rgb2gray(AA);
        I = 255 - A(:, :, 3);
%         I = 255 - rgb2gray(A);
%         I = double(I > 0);
        BW = im2bw(I, graythresh(I));
        [B,L] = bwboundaries(BW,'noholes');
        max_length = 0;
        for k = 1 : length(B)
            if(size(B{k}, 1) > max_length)
                ind = k;
                max_length = size(B{k}, 1);
            end
        end
        fprintf('lengthB: %d, max_length: %d \n', length(B), max_length);
        if(length(B) ~= 1)
            fprintf('warning: i: %d!\n', i);
        end
        boundary = B{ind};
        boundary = boundary';
        lb = size(boundary, 2);
    end
    figure(10);clf
    figure(11);clf
    Ns = [50, 100, 200, 400];%, 150];
    tab = zeros(length(Ns), 5);
    for i = 1 : length(Ns)
%         boundary1 = ReSampleCurve([boundary, boundary(:, 1)], Ns(i) + 1);
%         boundary1 = boundary1(:, 1 : end - 1);
        boundary1 = boundary(:, round(1 : lb / Ns(i) : end));
        
        sf = ceil(lb / length(Ns) / 2);
        boundaryshift = [boundary(:, sf : end), boundary(:, 1 : sf - 1)];
        boundary2 = boundaryshift(:, round(1 : lb / Ns(i) : end));
%         boundary2 = ReSampleCurve([boundaryshift, boundaryshift(:, 1)], Ns(i) + 1);
%         boundary2 = boundary2(:, 1 : end - 1);
        if(Ns(i) > 500)
            [tab(i, 2), tab(i, 3), tab(i, 4), tab(i, 5)] = OneSample(boundary1, boundary2, 1, i, 1);
        else
            [tab(i, 2), tab(i, 3), tab(i, 4), tab(i, 5)] = OneSample(boundary1, boundary2, 1, i, 0);
        end
    end

%     boundary1 = ReSampleCurve([boundary, boundary(:, 1)], 100 + 1);
%     boundary1 = boundary1(:, 1 : end - 1);
%     OneSample(boundary1, boundary1, 1, length(Ns) + 1, 0);
lb
    tab
end

function [min_f, min_fDP, RQNtimecost, DPtimecost] = OneSample(C1, C2, isplot, i, onlyRQN)
    min_f = 0;
    min_fDP = 0;
    RQNtimecost = 0;
    DPtimecost = 0;

    isplot = 1;%%---
    r = 1;
    rand('state', r);
    randn('state', r);

    N = (size(C1, 2)*1 + 1);
    C1b = [C1, C1(:, 1)];
    C2b = [C2, C2(:, 1)];
    C1 = C1b';
    C2 = C2b';

    rotated = 1;
    isclosed = 1;
    onlyDP = 0;
    auto = 0;
    [XQNopt, swap2, QNfopts, QNcomtime] = TestElasticCurvesRO(C1, C2, 0.01, rotated, isclosed, onlyDP, 4, 'LRBFGS', auto);
    min_f = QNfopts(1);
    RQNtimecost = QNcomtime(1);
    fprintf('RQN time cost: %f, min f: %f, \n', QNcomtime(1), QNfopts(1));
    if(onlyRQN)
        return;
    end
%%=====================Dynamic programming=======================
    onlyDP = 1;
    [XCDopt, swap1, CDfopts, CDcomtime] = TestElasticCurvesRO(C1, C2, 0, rotated, isclosed, onlyDP, 4, '', auto);
    min_fDP = CDfopts(1);
    DPtimecost = CDcomtime(1);
    fprintf('CD1H time cost: %f, min f: %f, \n', CDcomtime(1), CDfopts(1));

    fprintf('fQN:%e, fDP:%e\n', min_f, min_fDP);
    fprintf('tQN:%f, tDP:%f\n', RQNtimecost, DPtimecost);
end

