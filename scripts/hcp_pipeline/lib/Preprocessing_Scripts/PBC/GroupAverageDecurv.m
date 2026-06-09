function [ output_args ] = GroupAverageDecurv(leftmyelin,rightmyelin,leftcurv,rightcurv,outputleftmyelin,outputrightmyelin,myelin,curv,outputmyelin,smoothmyelin,outputsmoothmyelin,leftsmoothmyelin,rightsmoothmyelin,outputleftsmoothmyelin,outputrightsmoothmyelin,wb_command)
%UNTITLED6 Summary of this function goes here
%   Detailed explanation goes here

curv = ciftiopen(curv,wb_command);
myelin = ciftiopen(myelin,wb_command);
r= corrcoef([curv.cdata myelin.cdata]);
disp(['r=' num2str(r(1,2))])
p = polyfit(curv.cdata,myelin.cdata,1);
myelindecurv = myelin;
myelindecurv.cdata = myelin.cdata - curv.cdata*p(1,1);
ciftisave(myelindecurv,outputmyelin,wb_command);

leftmyelin = gifti(leftmyelin);
rightmyelin = gifti(rightmyelin);
leftcurv = gifti(leftcurv);
rightcurv = gifti(rightcurv);

leftmyelindecurv = leftmyelin;
rightmyelindecurv = rightmyelin;

leftmyelindecurv.cdata = leftmyelin.cdata - leftcurv.cdata*p(1,1);
rightmyelindecurv.cdata = rightmyelin.cdata - rightcurv.cdata*p(1,1);

save(leftmyelindecurv,outputleftmyelin);
save(rightmyelindecurv,outputrightmyelin);

smoothmyelin = ciftiopen(smoothmyelin,wb_command);
smoothmyelindecurv = smoothmyelin;
smoothmyelindecurv.cdata = smoothmyelin.cdata - curv.cdata*p(1,1);
ciftisave(smoothmyelindecurv,outputsmoothmyelin,wb_command);

leftsmoothmyelin = gifti(leftsmoothmyelin);
rightsmoothmyelin = gifti(rightsmoothmyelin);

leftsmoothmyelindecurv = leftsmoothmyelin;
rightsmoothmyelindecurv = rightsmoothmyelin;

leftsmoothmyelindecurv.cdata = leftsmoothmyelin.cdata - leftcurv.cdata*p(1,1);
rightsmoothmyelindecurv.cdata = rightsmoothmyelin.cdata - rightcurv.cdata*p(1,1);

save(leftsmoothmyelindecurv,outputleftsmoothmyelin);
save(rightsmoothmyelindecurv,outputrightsmoothmyelin);

end

