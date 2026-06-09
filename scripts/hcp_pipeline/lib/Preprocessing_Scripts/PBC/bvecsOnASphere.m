bvecs=load('bvecs_some_flipped')
bvecs256 = bvecs;
[x y z] = sphere;
X = bvecs256(1,:);
Y = bvecs256(2,:);
Z = bvecs256(3,:);
surf(x,y,z,'FaceColor','interp',...
'EdgeColor','none',...
'FaceLighting','phong')
axis equal
hold
plot3(X,Y,Z,'X')
camlight('headlight')
%Change Color Map to white under edit >> colormaps >> tools