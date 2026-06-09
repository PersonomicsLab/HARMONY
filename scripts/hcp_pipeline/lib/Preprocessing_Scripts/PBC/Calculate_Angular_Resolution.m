function [ output_args ] = Calculate_Angular_Resolution(dir,numfibers)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
    for i=1:(numfibers-1)
        for j=2:numfibers
            phA = niigzopen([dir '/mean_ph' num2str(i) 'samples']);
            phB = niigzopen([dir '/mean_ph' num2str(j) 'samples']);
            thA = niigzopen([dir '/mean_th' num2str(i) 'samples']);
            thB = niigzopen([dir '/mean_th' num2str(j) 'samples']);
            if phA.img == phB.img
                1 + 1;
            else
                pha = reshape(phA.img,(size(phA.img,1) * size(phA.img,2) * size(phA.img,3)),1);
                phb = reshape(phB.img,(size(phB.img,1) * size(phB.img,2) * size(phB.img,3)),1);
                tha = reshape(thA.img,(size(thA.img,1) * size(thA.img,2) * size(thA.img,3)),1);
                thb = reshape(thB.img,(size(thB.img,1) * size(thB.img,2) * size(thB.img,3)),1);
                angularresab = acos(cos(pha).*sin(tha).*cos(phb).*sin(thb) + sin(pha).*sin(tha).*sin(phb).*sin(thb) + cos(tha).*cos(thb));
                angularresAB = phA;
                angularresAB.img = reshape(angularresab,size(phA.img,1),size(phA.img,2),size(phA.img,3));
                index = find(angularresAB.img>(pi/2));
                angularresAB.img(index) = pi - angularresAB.img(index);
                name = [dir '/angular_resolution_fib' num2str(i) '_fib' num2str(j)];
                niigzsave(angularresAB,name);
                angularresAB_deg = phA;
                angularresAB_deg.img = angularresAB.img * (180/pi);
                name = [dir '/angular_resolution_fib' num2str(i) '_fib' num2str(j) '_deg'];
                niigzsave(angularresAB_deg,name);
                
            end
        end
    end
end
