function stress = FEMStressAtPoint2D(fem,gpos)
% ================================================================
% 功能：计算 FEM 在任意点 gpos 处的应力
% 注意：gpos 必须位于矩形计算区域内。
% ================================================================

global L d Dmat;

nx = fem.nx;
ny = fem.ny;
dx = L/nx;
dy = d/ny;

% 找到所在单元编号，边界点做夹取处理
i = floor(gpos(1)/dx) + 1;
j = floor((gpos(2)+d/2)/dy) + 1;
i = max(1,min(nx,i));
j = max(1,min(ny,j));

eid = (j-1)*nx + i;
sctr = fem.cell(eid,:);
xe = fem.x(sctr,:);

% 矩形规则网格下，可直接由物理坐标反算自然坐标
x1 = xe(1,1);
y1 = xe(1,2);
xi  = 2*(gpos(1)-x1)/dx - 1;
eta = 2*(gpos(2)-y1)/dy - 1;
xi  = max(-1,min(1,xi));
eta = max(-1,min(1,eta));

[~,dNdxi] = LagrangeBasis('Q4',[xi,eta]);
J = dNdxi * xe;
dNdx = J \ dNdxi;

B = zeros(3,8);
B(1,1:2:end) = dNdx(1,:);
B(2,2:2:end) = dNdx(2,:);
B(3,1:2:end) = dNdx(2,:);
B(3,2:2:end) = dNdx(1,:);

dofs = zeros(1,8);
dofs(1:2:end) = 2*sctr - 1;
dofs(2:2:end) = 2*sctr;

strain = B * fem.u(dofs);
stress = Dmat * strain;
end
