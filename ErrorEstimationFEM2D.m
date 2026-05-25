function err = ErrorEstimationFEM2D(fem)
% ================================================================
% 功能：计算 FEM 应力相对 L2 误差
% ================================================================

global Dmat gsorder;

[W2,Q2] = Quadrature(gsorder,2);
num_sxx = 0.0; den_sxx = 0.0;
num_sxy = 0.0; den_sxy = 0.0;

for e = 1:size(fem.cell,1)
    sctr = fem.cell(e,:);
    xe = fem.x(sctr,:);

    for qid = 1:length(W2)
        pt = Q2(qid,:);
        wt = W2(qid);
        [N,dNdxi] = LagrangeBasis('Q4',pt);
        J = dNdxi * xe;
        detJ = det(J);
        dNdx = J \ dNdxi;
        gpos = N * xe;

        B = zeros(3,8);
        B(1,1:2:end) = dNdx(1,:);
        B(2,2:2:end) = dNdx(2,:);
        B(3,1:2:end) = dNdx(2,:);
        B(3,2:2:end) = dNdx(1,:);

        dofs = zeros(1,8);
        dofs(1:2:end) = 2*sctr - 1;
        dofs(2:2:end) = 2*sctr;

        strain = B * fem.u(dofs);
        sNum = Dmat * strain;
        sEx  = StressExact2D(gpos);

        num_sxx = num_sxx + (sNum(1)-sEx(1))^2 * wt * detJ;
        den_sxx = den_sxx + sEx(1)^2 * wt * detJ;
        num_sxy = num_sxy + (sNum(3)-sEx(3))^2 * wt * detJ;
        den_sxy = den_sxy + sEx(3)^2 * wt * detJ;
    end
end

err.sxx = sqrt(num_sxx/den_sxx);
err.sxy = sqrt(num_sxy/den_sxy);
end
