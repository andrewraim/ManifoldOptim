
% use vectors to store the upper-triangle matrices.
% 
% By Wen Huang

logind = find(triu(ones(1400, 1400), 1) ~= 0);
MDQNU_v = MDQNUC(logind);
% MIQNU_v = MIQNU(logind);
MDDP2U_v = MDDP2U(logind);
MDDP4U_v = MDDP4U(logind);
MDDP8U_v = MDDP8U(logind);
MDDP16U_v = MDDP16U(logind);

fprintf('MPEG7\n');
[sum(MDQNU_v < MDDP2U_v) / length(MDDP2U_v),
sum(MDQNU_v < MDDP4U_v) / length(MDDP2U_v),
sum(MDQNU_v < MDDP8U_v) / length(MDDP2U_v),
sum(MDQNU_v < MDDP16U_v) / length(MDDP2U_v)]

logind = find(triu(ones(1907, 1907), 1) ~= 0);
FDQNU_v = FDQNUC(logind);
% FIQNU_v = FIQNU(logind);
FDDP2U_v = FDDP2U(logind);
FDDP4U_v = FDDP4U(logind);
FDDP8U_v = FDDP8U(logind);
FDDP16U_v = FDDP16U(logind);

fprintf('FLAVIA\n');
[sum(FDQNU_v < FDDP2U_v) / length(FDDP2U_v),
sum(FDQNU_v < FDDP4U_v) / length(FDDP2U_v),
sum(FDQNU_v < FDDP8U_v) / length(FDDP2U_v),
sum(FDQNU_v < FDDP16U_v) / length(FDDP2U_v)]
