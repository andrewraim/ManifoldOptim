function aaa()
    CR1H_f = load('PaperExp4CD1H_f.txt');
    LRBFGS_f = load('PaperExp4LRBFGS_f.txt');

    CR1Have = sum(CR1H_f) / size(CR1H_f, 1)
    tol = 1e-3;
    for i = 1 : size(CR1H_f, 2)
        CR1Hnum(i) = length(find(CR1H_f(:, i) < tol));
    end
    CR1Hnum

    LRBFGSave = sum(LRBFGS_f) / size(LRBFGS_f, 1)
    for i = 1 : size(LRBFGS_f, 2)
        LRBFGSnum(i) = length(find(LRBFGS_f(:, i) < tol));
    end
    LRBFGSnum
    
%     find(LRBFGS_f(:, 5) < 5e-4)
    
%     find(LRBFGS_f(:, 2) < 1e-5)
%     find(LRBFGS_f(:, 9) < 1e-5)
%     max(LRBFGS_f(:, 2))
end