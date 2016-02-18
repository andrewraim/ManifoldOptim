function MTestStieBrockett()
    rand('state', 1);
    randn('state', 1);
    n = 10;
    p = 4;
    B = randn(n, n);
    B = B + B';
    D = (p:-1:1)';
    Xinitial = orth(randn(n, p));
%     SolverParams.method = 'LRBFGS';
    SolverParams.method = 'RTRSR1';
%     SolverParams.method = 'RTRNewton';
    SolverParams.IsCheckParams = 1;
    SolverParams.Max_Iteration = 2000;
    SolverParams.LengthSY = 4;
    SolverParams.DEBUG = 1;
    HasHHR = 0;
    [Xopt, f, gf, gfgf0, iter, nf, ng, nR, nV, nVp, nH, ComTime] = TestStieBrockett(B, D, Xinitial, HasHHR, SolverParams);
end
