function [S] = bedpostx_model(bvecs,bvals,theta,phi,f,d);

%bvecsxflip=bvecs;bvecsxflip(1,:)=-bvecsxflip(1,:);
%bvecs=[bvecs bvecsxflip];
%bvals=[bvals bvals];
S=zeros(length(bvecs),1);

for i=1:length(theta)
  R=[cos(phi(i))*sin(theta(i)) -sin(phi(i))*sin(theta(i))  0;
     sin(phi(i))*sin(theta(i)) cos(phi(i))*sin(theta(i))   0; 
     cos(theta(i))          0          sin(theta(i))];
  A{i}=R*[1 0 0; 0 0 0;0 0 0]*R';

end

for i=1:length(bvecs)
  bv=bvecs(:,i);
  S(i)=(1-sum(f))*exp(-bvals(i)*d);
  for fib=1:length(theta)

    S(i)=S(i)+f(fib)*exp(-bvals(i)*bv'*A{fib}*bv*d);
  end
  
end

%for i=1:length(theta)
%  x=[cos(phi(i))*sin(theta(i)); sin(phi(i))*sin(theta(i));cos(theta(i))];
%  l=line33([0 0 0;x']/2);
%  set(l,'linewidth',3,'color','r')
%end
%hold on;
%s=repmat(S,1,3).*bvecs';
%s2=s;%s2(:,1)=-s2(:,1);
%s=[s;s2];
%plot3(s(:,1),s(:,2),s(:,3),'.');
%axis image

function l=line33(R)
l=line(R(:,1),R(:,2),R(:,3));