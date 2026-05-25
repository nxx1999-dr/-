function traction = RightEndTraction2D(y,loadType)
% ================================================================
% 功能：返回右端边界 x=L 处的面力向量 [t_x; t_y]
%
% exact_parabolic：采用与题目解析应力一致的剪力分布
%   t_y = sigma_xy(L,y) = -6P/d^3 * (d^2/4 - y^2)
%   其沿高度积分的合力为 -P。
%
% uniform：采用均布竖向面力
%   t_y = -P/d
%   其沿高度积分的合力同样为 -P。
% ================================================================

global P d;

if nargin < 2
    loadType = 'exact_parabolic';
end

switch lower(loadType)
    case {'exact','exact_parabolic','parabolic'}
        tx = 0.0;
        ty = -6*P/d^3 * (d^2/4 - y^2);
    case {'uniform','constant'}
        tx = 0.0;
        ty = -P/d;
    otherwise
        error('Unknown loadType. Use exact_parabolic or uniform.');
end

traction = [tx; ty];
end
