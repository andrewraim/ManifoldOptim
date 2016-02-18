
% if(~exist('FDDP2U'))
FDDP2U = load(['CurvesHalfFLAVIA_CD1H2f']);
FDDP4U = load(['CurvesHalfFLAVIA_CD1H4f']);
FDDP8U = load(['CurvesHalfFLAVIA_CD1H8f']);
FDDP16U = load(['CurvesHalfFLAVIA_CD1H16f']);
FDDP32U = load(['CurvesHalfFLAVIA_CD1H32f']);

FTDP2U = load(['CurvesHalfFLAVIA_CD1H2t']);
FTDP4U = load(['CurvesHalfFLAVIA_CD1H4t']);
FTDP8U = load(['CurvesHalfFLAVIA_CD1H8t']);
FTDP16U = load(['CurvesHalfFLAVIA_CD1H16t']);
FTDP32U = load(['CurvesHalfFLAVIA_CD1H32t']);

FDQNUC = load(['CurvesHalfFLAVIA_ROPTf_Complex']);
FTQNUC = load(['CurvesHalfFlAVIA_ROPTt_Complex']);
FIQNUC = load(['CurvesHalfFLAVIA_ROPTlms_Complex']); %% number of initial points
FNQNUC = load(['CurvesHalfFLAVIA_ROPTns_Complex']); %% the value of Ns

FDQNUS = load(['CurvesHalfFLAVIA_ROPTf_Simple']);
FTQNUS = load(['CurvesHalfFlAVIA_ROPTt_Simple']);
FIQNUS = load(['CurvesHalfFLAVIA_ROPTlms_Simple']); %% number of initial points
FNQNUS = load(['CurvesHalfFLAVIA_ROPTns_Simple']); %% the value of Ns
% end

% if(~exist('MDDP2U'))
MDDP2U = load(['CurvesHalfMPEG7_CD1H2f']);
MDDP4U = load(['CurvesHalfMPEG7_CD1H4f']);
MDDP8U = load(['CurvesHalfMPEG7_CD1H8f']);
MDDP16U = load(['CurvesHalfMPEG7_CD1H16f']);
MDDP32U = load(['CurvesHalfMPEG7_CD1H32f']);

MTDP2U = load(['CurvesHalfMPEG7_CD1H2t']);
MTDP4U = load(['CurvesHalfMPEG7_CD1H4t']);
MTDP8U = load(['CurvesHalfMPEG7_CD1H8t']);
MTDP16U = load(['CurvesHalfMPEG7_CD1H16t']);
MTDP32U = load(['CurvesHalfMPEG7_CD1H32t']);

MDQNUC = load(['CurvesHalfMPEG7_ROPTf_Complex']);
MTQNUC = load(['CurvesHalfMPEG7_ROPTt_Complex']);
MIQNUC = load(['CurvesHalfMPEG7_ROPTlms_Complex']); %% number of initial points
MNQNUC = load(['CurvesHalfMPEG7_ROPTns_Complex']); %% the value of Ns

MDQNUS = load(['CurvesHalfMPEG7_ROPTf_Simple']);
MTQNUS = load(['CurvesHalfMPEG7_ROPTt_Simple']);
MIQNUS = load(['CurvesHalfMPEG7_ROPTlms_Simple']); %% number of initial points
MNQNUS = load(['CurvesHalfMPEG7_ROPTns_Simple']); %% the value of Ns
% end