function v = NodeInSupport2D(gpos)
% ================================================================
% 功能：寻找计算点 gpos 的支持域节点
%
% 输入：gpos = [x, y]
% 输出：v 为支持域内节点编号
% ================================================================

global x support;

dx = x(:,1) - gpos(1);
dy = x(:,2) - gpos(2);
r  = sqrt(dx.^2 + dy.^2) ./ support;

v = find(r < 1.0 + 1.0e-12);

% 为避免边界附近支持节点过少导致 MLS 矩阵奇异，做一个保护。
% 二维线性基函数 [1,x,y] 至少需要 3 个非共线节点；实际计算建议更多。
if length(v) < 6
    [~,idx] = sort(r,'ascend');
    v = idx(1:min(8,length(idx)));
end
end
