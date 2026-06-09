function r = corr_gpu(a,b)

n = length(a);
aa = a.^2;
bb = b.^2;
ab = a.*b;
asum = 0;
bsum = 0;
aasum = 0;
bbsum = 0;
absum = 0;

for i = 1:n
    
    asum = asum + a(i);
    bsum = bsum + b(i);
    aasum = aasum + aa(i);
    bbsum = bbsum + bb(i);
    absum = absum + ab(i);

end

asuma = asum.^2;
bsumb = bsum.^2;

r = (absum - (asum*bsum)/n)/sqrt((aasum-(asuma/n))*(bbsum-(bsumb/n)));

end