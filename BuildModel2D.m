function BuildModel2D
% ================================================================
% 功能：生成 EFGM 节点、背景积分单元和节点支持域半径
%
% 与 1D 程序 BuildModelps.m 的对应关系：
% 1D：在 [0,Lx] 上生成线节点和线积分单元；
% 2D：在 [0,L] × [-d/2,d/2] 上生成矩形节点和 Q4 背景积分单元。
% ================================================================

global x cell support L d nxEFG nyEFG dmax;

nodeNum = (nxEFG+1)*(nyEFG+1);
x = zeros(nodeNum,2);

% 节点编号规则：先沿 x 方向编号，再沿 y 方向逐行编号
count = 0;
for j = 1:(nyEFG+1)
    yj = -d/2 + (j-1)*d/nyEFG;
    for i = 1:(nxEFG+1)
        xi = (i-1)*L/nxEFG;
        count = count + 1;
        x(count,:) = [xi, yj];
    end
end

% Q4 背景积分单元：节点顺序为 1-2-3-4，即左下、右下、右上、左上
cell = zeros(nxEFG*nyEFG,4);
count = 0;
for j = 1:nyEFG
    for i = 1:nxEFG
        n1 = (j-1)*(nxEFG+1) + i;
        n2 = n1 + 1;
        n4 = j*(nxEFG+1) + i;
        n3 = n4 + 1;
        count = count + 1;
        cell(count,:) = [n1, n2, n3, n4];
    end
end

% 支持域半径。二维圆形支持域，半径取网格尺度的 dmax 倍。
dx = L/nxEFG;
dy = d/nyEFG;
support = dmax * max(dx,dy) * ones(nodeNum,1);
end
