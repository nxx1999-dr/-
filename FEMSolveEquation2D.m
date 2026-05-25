function fem = FEMSolveEquation2D(nx,ny,loadType)
% ================================================================
% 功能：采用 Q4 四节点等参有限元求解同一悬臂梁问题
%
% FEM 用于与 EFGM 进行对比，并考察不同网格密度下
% sigma_xx 和 sigma_xy 的误差收敛规律。
% ================================================================

global x Dmat gsorder L;

[xfem,cellfem] = BuildFEMMesh2D(nx,ny);
nodeNum = size(xfem,1);
ndof = 2*nodeNum;

K = sparse(ndof,ndof);
f = zeros(ndof,1);

[W2,Q2] = Quadrature(gsorder,2);

% -------------------------- 刚度矩阵 ----------------------------
for e = 1:size(cellfem,1)
    sctr = cellfem(e,:);
    xe = xfem(sctr,:);
    Ke = zeros(8,8);

    for qid = 1:length(W2)
        pt = Q2(qid,:);
        wt = W2(qid);
        [~,dNdxi] = LagrangeBasis('Q4',pt);
        J = dNdxi * xe;
        detJ = det(J);
        dNdx = J \ dNdxi;

        B = zeros(3,8);
        B(1,1:2:end) = dNdx(1,:);
        B(2,2:2:end) = dNdx(2,:);
        B(3,1:2:end) = dNdx(2,:);
        B(3,2:2:end) = dNdx(1,:);

        Ke = Ke + B' * Dmat * B * wt * detJ;
    end

    dofs = zeros(1,8);
    dofs(1:2:end) = 2*sctr - 1;
    dofs(2:2:end) = 2*sctr;
    K(dofs,dofs) = K(dofs,dofs) + Ke;
end

% -------------------------- 右端边界载荷 ------------------------
[W1,Q1] = Quadrature(gsorder,1);
rightNodes = find(abs(xfem(:,1)-L) < 1.0e-10);
[~,ord] = sort(xfem(rightNodes,2));
rightNodes = rightNodes(ord);

for e = 1:(length(rightNodes)-1)
    sctr = rightNodes(e:e+1);
    xe = xfem(sctr,:);

    for qid = 1:length(W1)
        pt = Q1(qid,:);
        wt = W1(qid);
        [Nline,dNdxi] = LagrangeBasis('L2',pt);
        gpos = Nline * xe;
        J = dNdxi * xe;
        jac = norm(J);
        traction = RightEndTraction2D(gpos(2), loadType);

        fe = zeros(4,1);
        fe(1:2:end) = Nline' * traction(1) * wt * jac;
        fe(2:2:end) = Nline' * traction(2) * wt * jac;

        dofs = [2*sctr(1)-1, 2*sctr(1), 2*sctr(2)-1, 2*sctr(2)];
        f(dofs) = f(dofs) + fe;
    end
end

% -------------------------- 直接施加位移边界 --------------------
leftNodes = find(abs(xfem(:,1)) < 1.0e-10);
[~,midLocal] = min(abs(xfem(leftNodes,2)));
midNode = leftNodes(midLocal);

fixDofs = [2*leftNodes(:)-1; 2*midNode];  % ux=0 on left edge; uy=0 at middle point
fixDofs = unique(fixDofs);
allDofs = (1:ndof)';
freeDofs = setdiff(allDofs,fixDofs);

u = zeros(ndof,1);
u(freeDofs) = K(freeDofs,freeDofs) \ f(freeDofs);

% 输出为结构体，便于后处理
fem.x = xfem;
fem.cell = cellfem;
fem.u = u;
fem.nx = nx;
fem.ny = ny;
fem.nodeNum = nodeNum;
fem.fixedDofs = fixDofs;

% 避免污染 EFGM 的全局节点 x，这一行没有实际计算作用，只是提醒：
% FEM 使用 fem.x，EFGM 使用全局 x。
if isempty(x)
    disp('EFGM global node array is empty.');
end
end
