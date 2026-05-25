function stress = EFGMStressAtPoint2D(ucomp,gpos)
% ================================================================
% 功能：计算 EFGM 在任意点 gpos 处的应力
% ================================================================

global Dmat;

v = NodeInSupport2D(gpos);
[~,dphix,dphiy] = MLS_SF2D(gpos,v);

B = zeros(3,2*length(v));
B(1,1:2:end) = dphix;
B(2,2:2:end) = dphiy;
B(3,1:2:end) = dphiy;
B(3,2:2:end) = dphix;

dofs = zeros(1,2*length(v));
dofs(1:2:end) = 2*v - 1;
dofs(2:2:end) = 2*v;

strain = B * ucomp(dofs);
stress = Dmat * strain;
end
