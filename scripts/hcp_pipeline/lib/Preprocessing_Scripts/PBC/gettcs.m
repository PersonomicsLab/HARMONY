function [tc] = gettcs(roimasks,tempimg)

d=max(roimasks);
for i=1:d % cycle all labels
    tc(:,i)=(mean(tempimg(logical(roimasks == i),:)))';
end
