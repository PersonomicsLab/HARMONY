function [numclusters] = visualize_orientation(x,y,z,numfibers)

dir = '/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/data.bedpostX/';
colors = ['r'; 'b'; 'g'; 'y'];

rho = ones(1,100);
figure
[X Y Z] = sphere(100);
surf(X,Y,Z,'FaceColor','white','EdgeColor','none','FaceLighting','phong');
axis equal;
hold
for i = 1:numfibers
    i
    
    phi = niigzopen([dir 'merged_ph' num2str(i) 'samples']);
    theta = niigzopen([dir 'merged_th' num2str(i) 'samples']);
    
    for s = 1:50
        phvox(s) = phi.img(x+1,y+1,z+1,s);
    end
        
    for t = 1:50
        %thvox(t) = abs(theta.img(x+1,y+1,z+1,t));
        thvox(t) = theta.img(x+1,y+1,z+1,t);
    end
    
    for s = 1:50
        phiv = phi.img(x+1,y+1,z+1,s);
        sr = s + 50;
        if phiv < pi
            phvox(sr) = phiv + pi;
        else
            phvox(sr) = phiv - pi;
        end
    end
    
    for t = 1:50
        tr = t + 50;
        thvox(tr) = pi - theta.img(x+1,y+1,z+1,t);
    end
    
    [xpos,ypos,zpos] = sph2cart(thvox,phvox,rho);
    plot3(xpos,ypos,zpos,'o','Color',colors(i,:))
    
    clear phvox thvox
end
camlight('right')
camlight('headlight')


end

