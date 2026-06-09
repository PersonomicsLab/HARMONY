function [numclusters] = visualize_orientation_struct(SubDir,Struct,x,y,z,colorscheme)

%SubDir = '/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot';
BedpostXdir = [SubDir '/data.bedpostX'];
Struct = [SubDir '/ForFreeSurfer/' Struct '3'];
xfm = [SubDir '/ForFreeSurfer/xfms/standard2diff.mat'];
%xfm = [SubDir '/ForFreeSurfer/xfms/str2diff.mat'];

unix(['echo "' num2str(x) '" "' num2str(y) '" "' num2str(z) '" > ' SubDir '/ForFreeSurfer/tmp.txt']);

[ var1, x ] = unix(['LD_LIBRARY_PATH=/usr/lib:$LD_LIBRARY_PATH; img2imgcoord -src ' Struct ' -dest ' BedpostXdir '/mean_fsamples.nii.gz -xfm ' xfm ' -vox ' SubDir '/ForFreeSurfer/tmp.txt | tail -1 | head -1 | cut -d " " -f 1']);
[ var1, y ] = unix(['LD_LIBRARY_PATH=/usr/lib:$LD_LIBRARY_PATH; img2imgcoord -src ' Struct ' -dest ' BedpostXdir '/mean_fsamples.nii.gz -xfm ' xfm ' -vox ' SubDir '/ForFreeSurfer/tmp.txt | tail -1 | head -1 | cut -d " " -f 3']);
[ var1, z ] = unix(['LD_LIBRARY_PATH=/usr/lib:$LD_LIBRARY_PATH; img2imgcoord -src ' Struct ' -dest ' BedpostXdir '/mean_fsamples.nii.gz -xfm ' xfm ' -vox ' SubDir '/ForFreeSurfer/tmp.txt | tail -1 | head -1 | cut -d " " -f 5']);

unix(['rm ' SubDir '/ForFreeSurfer/tmp.txt']);

x = round(str2num(x))
x = 128 - x -1;
y = round(str2num(y))
z = round(str2num(z))


colors = ['r'; 'b'; 'g'; 'y'];

rho = ones(1,100);
figure
[X Y Z] = sphere(100);
surf(X,Y,Z,'FaceColor','white','EdgeColor','none','FaceLighting','phong');
axis equal;
hold
for i = 1:3
    i
    
    fmean = niigzopen([BedpostXdir '/mean_f' num2str(i) 'samples']);
    
    fmean.img(x+1,y+1,z+1)
    
    if fmean.img(x+1,y+1,z+1) > 0.05
    
        phi = niigzopen([BedpostXdir '/merged_ph' num2str(i) 'samples']);
        theta = niigzopen([BedpostXdir '/merged_th' num2str(i) 'samples']);

        for s = 1:50
            phvox(s) = phi.img(x+1,y+1,z+1,s);
        end

        for t = 1:50
            %thvox(t) = abs(theta.img(x+1,y+1,z+1,t));
            thvox(t) = theta.img(x+1,y+1,z+1,t) - (pi/2);
        end
        
        count = 0;
        tnuoc = 0;
        for s = 1:50
            phiv = phi.img(x+1,y+1,z+1,s);
            sr = s + 50;
            %if phiv < pi
            if phiv > 0
                phvox(sr) = phiv - pi;
            else
                phvox(sr) = phiv + pi;
            end
        end

        for t = 1:50
            tr = t + 50;
            thvox(tr) = (theta.img(x+1,y+1,z+1,t) - (pi/2)) * -1;
            %if thv > (pi/2)
                %thvox(tr) = thv - (pi/2);
            %else
                %thvox(tr) = thv + (pi/2);
            %end
        end

        [xpos,ypos,zpos] = sph2cart(phvox,thvox,rho);

        for n=1:100
            switch colorscheme
                case 'rgb'
                    plot3(xpos(n),ypos(n),zpos(n),'o','Color',[abs(xpos(n)) abs(ypos(n)) abs(zpos(n))])
                case 'fib'
                    plot3(xpos(n),ypos(n),zpos(n),'o','Color',colors(i,:))
            end
        end

        clear phvox thvox
        
        %for n=1:100
            %plot3(xpos(n),ypos(n),zpos(n),'o','Color',colors(i,:))
            %camlight('right')
            %camlight('headlight')
            %pause(.5)
        %end

    else
        break
    end
end

camlight('right')
camlight('headlight')


end

