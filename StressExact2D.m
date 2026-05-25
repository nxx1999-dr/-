function stress = StressExact2D(gpos)
% ================================================================
% 功能：题目给定的解析应力解
%
% stress = [sigma_xx; sigma_yy; sigma_xy]
% ================================================================

global L d P;

xx = gpos(1);
yy = gpos(2);

sigma_xx = 12*P*(L-xx)*yy/d^3;
sigma_yy = 0.0;
sigma_xy = -6*P/d^3 * (d^2/4 - yy^2);

stress = [sigma_xx; sigma_yy; sigma_xy];
end
