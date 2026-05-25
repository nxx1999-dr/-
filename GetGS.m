function gs = GetGS(cell,x,order,dimen)
% ================================================================
% 功能：计算背景积分单元或 FEM 单元内的高斯点物理坐标、权重和 Jacobi
%
% 输出 gs 的列含义：
% dimen = 1: [x, weight, jac]
% dimen = 2: [x, y, weight, detJ]
% ================================================================

if nargin < 4
    dimen = 2;
end

if dimen == 1
    latype = 'L2';
    cellen = 2;
elseif dimen == 2
    latype = 'Q4';
    cellen = 4;
else
    error('This assignment code only uses 1D and 2D quadrature.');
end

[W,Q] = Quadrature(order,dimen);
gs = zeros(size(cell,1)*length(W),dimen+2);
count = 0;

for e = 1:size(cell,1)
    sctr = cell(e,1:cellen);
    xe = x(sctr,1:dimen);
    for q = 1:length(W)
        pt = Q(q,:);
        [N,dNdxi] = LagrangeBasis(latype,pt);
        J = dNdxi * xe;
        count = count + 1;
        gs(count,1:dimen) = N * xe;
        gs(count,dimen+1) = W(q);
        if dimen == 1
            gs(count,dimen+2) = norm(J);
        else
            gs(count,dimen+2) = det(J);
        end
    end
end
end
