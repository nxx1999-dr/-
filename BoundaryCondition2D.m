function [f,G,q] = BoundaryCondition2D(loadType)
% ================================================================
% 功能：构造 EFGM 外载荷向量和本质边界条件矩阵
%
% 本题边界条件：
% 1. 左端 x=0：限制水平方向位移 u_x = 0；
% 2. 左端中点 (0,0)：再限制 u_y = 0，以消除刚体位移；
% 3. 右端 x=L：施加竖向边界力。
%
% 由于 EFGM 形函数不满足 Kronecker-delta 性质，不能像 FEM 那样
% 直接修改节点位移。因此这里采用拉格朗日乘子法施加位移约束。
% ================================================================

global x L d gsorder;

nodeNum = size(x,1);
ndof = 2*nodeNum;
f = zeros(ndof,1);

% -------------------------- 右端边界载荷 ------------------------
[W1,Q1] = Quadrature(gsorder,1);
rightNodes = find(abs(x(:,1)-L) < 1.0e-10);
[~,ord] = sort(x(rightNodes,2));
rightNodes = rightNodes(ord);

for e = 1:(length(rightNodes)-1)
    sctr = rightNodes(e:e+1);
    xe = x(sctr,:);

    for qid = 1:length(W1)
        pt = Q1(qid,:);
        wt = W1(qid);
        [Nline,dNdxi] = LagrangeBasis('L2',pt);
        gpos = Nline * xe;
        J = dNdxi * xe;
        jac = norm(J);

        traction = RightEndTraction2D(gpos(2), loadType);  % [tx; ty]
        v = NodeInSupport2D(gpos);
        [phi,~,~] = MLS_SF2D(gpos,v);

        for a = 1:length(v)
            ia = v(a);
            f(2*ia-1) = f(2*ia-1) + phi(a)*traction(1)*wt*jac;
            f(2*ia)   = f(2*ia)   + phi(a)*traction(2)*wt*jac;
        end
    end
end

% -------------------------- 位移边界条件 ------------------------
leftNodes = find(abs(x(:,1)) < 1.0e-10);
[~,ord] = sort(x(leftNodes,2));
leftNodes = leftNodes(ord);

% 约束个数：左边所有点约束 ux；左端中点额外约束 uy
nConstr = length(leftNodes) + 1;
G = zeros(ndof,nConstr);
q = zeros(nConstr,1);

c = 0;

% 约束 ux(0,y)=0
for k = 1:length(leftNodes)
    gpos = x(leftNodes(k),:);
    v = NodeInSupport2D(gpos);
    [phi,~,~] = MLS_SF2D(gpos,v);

    c = c + 1;
    for a = 1:length(v)
        ia = v(a);
        G(2*ia-1,c) = G(2*ia-1,c) + phi(a);
    end
    q(c) = 0.0;
end

% 约束 uy(0,0)=0。若没有精确中点节点，则取距离 (0,0) 最近的左端节点。
[~,midLocal] = min(abs(x(leftNodes,2)));
midNode = leftNodes(midLocal);
gpos = x(midNode,:);
v = NodeInSupport2D(gpos);
[phi,~,~] = MLS_SF2D(gpos,v);

c = c + 1;
for a = 1:length(v)
    ia = v(a);
    G(2*ia,c) = G(2*ia,c) + phi(a);
end
q(c) = 0.0;

% 小检查：中点是否足够接近 y=0
if abs(gpos(2)) > d/(2*max(2,length(leftNodes)))
    warning('The selected left middle point is not exactly y = 0. Consider using even nyEFG.');
end
end
