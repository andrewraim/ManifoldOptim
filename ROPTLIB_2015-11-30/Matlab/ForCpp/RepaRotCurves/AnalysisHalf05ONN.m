
% Compute 1NN for the distance matrices of the FLAVIA and MPEG7 data sets.
% 
% By Wen Huang
%% 1020
onnMQNS = nearest_neighbor_Half(FDQNUS);
onnMQNC = nearest_neighbor_Half(FDQNUC);
onnMDP2 = nearest_neighbor_Half(FDDP2U);
onnMDP4 = nearest_neighbor_Half(FDDP4U);
onnMDP8 = nearest_neighbor_Half(FDDP8U);
onnMDP16 = nearest_neighbor_Half(FDDP16U);
onnMDP32 = nearest_neighbor_Half(FDDP32U);

'FLAVIA'
[]
[onnMQNS(end), onnMQNC(end), onnMDP16(end), onnMDP8(end), onnMDP4(end), onnMDP2(end)] * 100


% Compute 1NN for the distance matrices of the FLAVIA and MPEG7 data sets.
% 
% By Wen Huang

%% 1020
onnMQNS = nearest_neighbor_Half(MDQNUS);
onnMQNC = nearest_neighbor_Half(MDQNUC);
onnMDP2 = nearest_neighbor_Half(MDDP2U);
onnMDP4 = nearest_neighbor_Half(MDDP4U);
onnMDP8 = nearest_neighbor_Half(MDDP8U);
onnMDP16 = nearest_neighbor_Half(MDDP16U);
onnMDP32 = nearest_neighbor_Half(MDDP32U);

'MPEG7'
[onnMQNC(end), onnMQNS(end), onnMDP16(end), onnMDP8(end), onnMDP4(end), onnMDP2(end)] * 100

