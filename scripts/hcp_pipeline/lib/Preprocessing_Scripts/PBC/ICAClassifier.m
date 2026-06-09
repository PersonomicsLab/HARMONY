function [ output_args ] = ICAClassifier(melodic_mix,melodic_IC,mask,signalpowerspect,noisepowerspect,grey,veins,signalname,noisename,TR)
%Classify ICA Components Based On Spectra and Spatial Location

f=1/TR;
win=50;

temporal = load(melodic_mix);

load(signalpowerspect,'signalpowerspect');
load(noisepowerspect,'noisepowerspect');

for i = 1:size(temporal,2)
    [P(:,i),hz] = pwelch(temporal(:,i),win,win/2,2^(nextpow2(win)+1),f);
end

rsignal = corrcoef([signalpowerspect P]);
rnoise = corrcoef([noisepowerspect P]);

signal = find(rsignal(2:end,1) > 0.8 & rnoise(2:end,1) < 0.8);
all = zeros(size(temporal,2),1);
all(signal) = 1;
noise = find(all == 0);

two = 1+1;

spatial = niigzopen(melodic_IC);
mask = niigzopen(mask);
grey = niigzopen(grey);
veins = niigzopen(veins);

DDmask = reshape(mask.img, size(mask.img,1)*size(mask.img,2)*size(mask.img,3),1);
DDgrey = reshape(grey.img, size(grey.img,1)*size(grey.img,2)*size(grey.img,3),1);
DDveins = reshape(veins.img, size(veins.img,1)*size(veins.img,2)*size(veins.img,3),1);
DDspatial = reshape(spatial.img, size(spatial.img,1)*size(spatial.img,2)*size(spatial.img,3),size(spatial.img,4));

DDmaskl = DDmask == 1;

DDgreymasked = DDgrey(DDmaskl);
DDveinsmasked = DDveins(DDmaskl);
DDspatialmasked = DDspatial(DDmaskl,:);

end

