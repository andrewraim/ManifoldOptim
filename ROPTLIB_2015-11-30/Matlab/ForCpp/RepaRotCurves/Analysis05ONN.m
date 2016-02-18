
% Compute 1NN for the distance matrices of the FLAVIA and MPEG7 data sets.
% 
% By Wen Huang
%% 1020
onnMQNS = nearest_neighbor(FDQNUS);
onnMQNC = nearest_neighbor(FDQNUC);
onnMDP2 = nearest_neighbor(FDDP2U);
onnMDP4 = nearest_neighbor(FDDP4U);
onnMDP8 = nearest_neighbor(FDDP8U);
onnMDP16 = nearest_neighbor(FDDP16U);
onnMDP32 = nearest_neighbor(FDDP32U);

'FLAVIA'
[onnMQNC(end), onnMQNS(end), onnMDP16(end), onnMDP8(end), onnMDP4(end), onnMDP2(end)] * 100


% Compute 1NN for the distance matrices of the FLAVIA and MPEG7 data sets.
% 
% By Wen Huang

%% 1020
onnMQNS = nearest_neighbor(MDQNUS);
onnMQNC = nearest_neighbor(MDQNUC);
onnMDP2 = nearest_neighbor(MDDP2U);
onnMDP4 = nearest_neighbor(MDDP4U);
onnMDP8 = nearest_neighbor(MDDP8U);
onnMDP16 = nearest_neighbor(MDDP16U);
onnMDP32 = nearest_neighbor(MDDP32U);

'MPEG7'
[onnMQNC(end), onnMQNS(end), onnMDP16(end), onnMDP8(end), onnMDP4(end), onnMDP2(end)] * 100

