function [ output_args ] = BadRegistrationDistanceMap(origsphere,regsphere,finalsphere,metrictemplate,distancemap)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

Sulcsphere = gifti(origsphere);
Myelinsphere = gifti(regsphere);
RSNsphere = gifti(finalsphere);
gii = gifti(metrictemplate);
%Tim says he left out a step...
%MyelinBadDisplacement = (RSNsphere.vertices - Myelinsphere.vertices) - (Myelinsphere.vertices - Sulcsphere.vertices);
%MyelinDistance = sqrt(MyelinBadDisplacement(:,1).^2+MyelinBadDisplacement(:,2).^2+MyelinBadDisplacement(:,3).^2);

RSNMyelin = (RSNsphere.vertices - Myelinsphere.vertices);
RSNSulc = (RSNsphere.vertices - Sulcsphere.vertices);
%MyelinDistance = sqrt(RSNMyelin(:,1).^2+RSNMyelin(:,2).^2+RSNMyelin(:,3).^2) - sqrt(RSNSulc(:,1).^2+RSNSulc(:,2).^2+RSNSulc(:,3).^2);
%Invert so postive is good and negative is bad
MyelinDistance = sqrt(RSNSulc(:,1).^2+RSNSulc(:,2).^2+RSNSulc(:,3).^2) - sqrt(RSNMyelin(:,1).^2+RSNMyelin(:,2).^2+RSNMyelin(:,3).^2);

gii.cdata = MyelinDistance;
save(gii,distancemap);
end

