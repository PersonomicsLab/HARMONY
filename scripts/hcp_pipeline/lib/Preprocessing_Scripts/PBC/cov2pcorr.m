function grot = cov2pcorr(grot,rho)
      N=length(grot);
      grot=grot/sqrt(mean(diag(grot).^2));
      grot=-inv(grot+rho*eye(N));
      grot=(grot ./ repmat(sqrt(abs(diag(grot))),1,N)) ./ repmat(sqrt(abs(diag(grot)))',N,1);  grot(eye(N)>0)=0;
end
