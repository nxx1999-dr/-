function [N,dNdxi] = LagrangeBasis(typeL,coord)
% ================================================================
% 功能：L2 线单元与 Q4 四节点矩形单元的 Lagrange 形函数
% ================================================================

switch typeL
    case 'L2'
        xi = coord(1);
        N = [(1-xi)/2, (1+xi)/2];
        dNdxi = [-1/2, 1/2];

    case 'Q4'
        xi = coord(1);
        eta = coord(2);
        N = 1/4 * [(1-xi)*(1-eta), ...
                   (1+xi)*(1-eta), ...
                   (1+xi)*(1+eta), ...
                   (1-xi)*(1+eta)];
        % dNdxi 第一行为 dN/dxi，第二行为 dN/deta
        dNdxi = 1/4 * [-(1-eta),  (1-eta),  (1+eta), -(1+eta);
                       -(1-xi),  -(1+xi),   (1+xi),   (1-xi)];

    otherwise
        error('Unknown element type. Use L2 or Q4.');
end
end
