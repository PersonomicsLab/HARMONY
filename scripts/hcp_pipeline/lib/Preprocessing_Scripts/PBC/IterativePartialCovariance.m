function gpcov = IterativePartialCovariance(g)

N=size(g,1);

for i=1:N
    for j=i:N
        disp(['i=' num2str(i) ' j=' num2str(j)]);
        useinds = [1:(i - 1) (i + 1):(j - 1) (j + 1):N];
        gr=g([i j],:)-(g(useinds,:)'*(pinv(g(useinds,:)')*g([i j],:)'))';
        %gr=g([i j],:)-(g(setdiff([1:1:N],[i j]),:)'*(pinv(g(setdiff([1:1:N],[i j]),:)')*g([i j],:)'))';
        COV=cov(gr(1,:),gr(2,:)); gpcov(i,j)=COV(1,2); gpcov(j,i)=COV(1,2);
        disp(num2str(COV(1,2)));
    end
end
end