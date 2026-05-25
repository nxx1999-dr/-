function ucomp = SolveEquationEFGM2D(loadType)
% ================================================================
% 功能：组装并求解二维 EFGM 控制方程
%
% 控制方程采用拉格朗日乘子法施加本质边界条件：
% [ K  G ][ u      ] = [ f ]
% [ G' 0 ][ lambda ]   [ q ]
%
% ucomp 的自由度排列方式：
% 节点 i 的 x 位移为 ucomp(2*i-1)，y 位移为 ucomp(2*i)。
% ================================================================

global x cell Dmat gsorder;

nodeNum = size(x,1);
ndof = 2*nodeNum;

% 外载荷向量与约束矩阵
[f,G,q] = BoundaryCondition2D(loadType);

K = zeros(ndof,ndof);

% -------------------------- 刚度矩阵积分 ------------------------
for e = 1:size(cell,1)
    gs = GetGS(cell(e,:), x, gsorder, 2);

    for gp = 1:size(gs,1)
        gpos = gs(gp,1:2);
        wt   = gs(gp,3);
        jac  = gs(gp,4);

        v = NodeInSupport2D(gpos);
        [~,dphix,dphiy] = MLS_SF2D(gpos,v);

        B = zeros(3,2*length(v));
        B(1,1:2:end) = dphix;
        B(2,2:2:end) = dphiy;
        B(3,1:2:end) = dphiy;
        B(3,2:2:end) = dphix;

        Ke = B' * Dmat * B * wt * jac;

        dofs = zeros(1,2*length(v));
        dofs(1:2:end) = 2*v - 1;
        dofs(2:2:end) = 2*v;

        K(dofs,dofs) = K(dofs,dofs) + Ke;
    end
end

% -------------------------- 增广系统求解 ------------------------
nConstr = size(G,2);
KG = zeros(ndof+nConstr, ndof+nConstr);
KG(1:ndof,1:ndof) = K;
KG(1:ndof,ndof+1:end) = G;
KG(ndof+1:end,1:ndof) = G';

rhs = [f; q];
sol = KG \ rhs;

ucomp = sol(1:ndof);
end
