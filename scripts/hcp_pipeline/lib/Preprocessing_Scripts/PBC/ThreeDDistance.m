function [distmat] = ThreeDDistance(surf)

x = surf(:,1);
y = surf(:,2);
z = surf(:,3);

distmat = ((x(:, ones(length(x),1)) - x(:, ones(length(x),1))').^2 + (y(:, ones(length(y),1)) - y(:, ones(length(y),1))').^2 + (z(:, ones(length(z),1)) - z(:, ones(length(z),1))').^2).^(1/2);

end

