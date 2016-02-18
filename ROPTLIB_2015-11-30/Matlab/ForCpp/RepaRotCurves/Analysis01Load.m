
% if(~exist('FDDP2U'))
FDDP2U = load(['CurvesFLAVIA_CD1H2f']);
FDDP4U = load(['CurvesFLAVIA_CD1H4f']);
FDDP8U = load(['CurvesFLAVIA_CD1H8f']);
FDDP16U = load(['CurvesFLAVIA_CD1H16f']);
FDDP32U = load(['CurvesFLAVIA_CD1H32f']);

FTDP2U = load(['CurvesFLAVIA_CD1H2t']);
FTDP4U = load(['CurvesFLAVIA_CD1H4t']);
FTDP8U = load(['CurvesFLAVIA_CD1H8t']);
FTDP16U = load(['CurvesFLAVIA_CD1H16t']);
FTDP32U = load(['CurvesFLAVIA_CD1H32t']);

FDQNUC = load(['CurvesFLAVIA_ROPTf_Complex']);
FTQNUC = load(['CurvesFlAVIA_ROPTt_Complex']);
FIQNUC = load(['CurvesFLAVIA_ROPTlms_Complex']); %% number of initial points
FNQNUC = load(['CurvesFLAVIA_ROPTns_Complex']); %% the value of Ns

FDQNUS = load(['CurvesFLAVIA_ROPTf_Simple']);
FTQNUS = load(['CurvesFlAVIA_ROPTt_Simple']);
FIQNUS = load(['CurvesFLAVIA_ROPTlms_Simple']); %% number of initial points
FNQNUS = load(['CurvesFLAVIA_ROPTns_Simple']); %% the value of Ns
% end

% if(~exist('MDDP2U'))
MDDP2U = load(['CurvesMPEG7_CD1H2f']);
MDDP4U = load(['CurvesMPEG7_CD1H4f']);
MDDP8U = load(['CurvesMPEG7_CD1H8f']);
MDDP16U = load(['CurvesMPEG7_CD1H16f']);
MDDP32U = load(['CurvesMPEG7_CD1H32f']);

MTDP2U = load(['CurvesMPEG7_CD1H2t']);
MTDP4U = load(['CurvesMPEG7_CD1H4t']);
MTDP8U = load(['CurvesMPEG7_CD1H8t']);
MTDP16U = load(['CurvesMPEG7_CD1H16t']);
MTDP32U = load(['CurvesMPEG7_CD1H32t']);

MDQNUC = load(['CurvesMPEG7_ROPTf_Complex']);
MTQNUC = load(['CurvesMPEG7_ROPTt_Complex']);
MIQNUC = load(['CurvesMPEG7_ROPTlms_Complex']); %% number of initial points
MNQNUC = load(['CurvesMPEG7_ROPTns_Complex']); %% the value of Ns

MDQNUS = load(['CurvesMPEG7_ROPTf_Simple']);
MTQNUS = load(['CurvesMPEG7_ROPTt_Simple']);
MIQNUS = load(['CurvesMPEG7_ROPTlms_Simple']); %% number of initial points
MNQNUS = load(['CurvesMPEG7_ROPTns_Simple']); %% the value of Ns
% end