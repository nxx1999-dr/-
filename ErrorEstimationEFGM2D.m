function err = ErrorEstimationEFGM2D(ucomp)
% ================================================================
% 功能：计算 EFGM 应力相对 L2 误差
%
% err.sxx = ||sigma_xx^num - sigma_xx^exact|| / ||sigma_xx^exact||
% err.sxy = ||sigma_xy^num - sigma_xy^exact|| / ||sigma_xy^exact||
% ================================================================

global x cell gsorder;

num_sxx = 0.0; den_sxx = 0.0;
num_sxy = 0.0; den_sxy = 0.0;

for e = 1:size(cell,1)
    gs = GetGS(cell(e,:), x, gsorder, 2);
    for gp = 1:size(gs,1)
        gpos = gs(gp,1:2);
        wt   = gs(gp,3);
        jac  = gs(gp,4);

        sNum = EFGMStressAtPoint2D(ucomp,gpos);
        sEx  = StressExact2D(gpos);

        num_sxx = num_sxx + (sNum(1)-sEx(1))^2 * wt * jac;
        den_sxx = den_sxx + sEx(1)^2 * wt * jac;
        num_sxy = num_sxy + (sNum(3)-sEx(3))^2 * wt * jac;
        den_sxy = den_sxy + sEx(3)^2 * wt * jac;
    end
end

err.sxx = sqrt(num_sxx/den_sxx);
err.sxy = sqrt(num_sxy/den_sxy);
end
