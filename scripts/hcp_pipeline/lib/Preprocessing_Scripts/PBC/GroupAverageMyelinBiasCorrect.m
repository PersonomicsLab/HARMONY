function [ output_args ] = GroupAverageMyelinBiasCorrect(sigma,leftsurface,rightsurface,leftinput,rightinput,leftsmoothedinput,rightsmoothedinput,leftbiasfield,rightbiasfield,leftsmoothedbiasfield,rightsmoothedbiasfield,leftoutput,rightoutput,leftsmoothedoutput,rightsmoothedoutput,wb_command)

L_humanmyelin = gifti(leftinput);
R_humanmyelin = gifti(rightinput);
L_humansmoothmyelin = gifti(leftsmoothedinput);
R_humansmoothmyelin = gifti(rightsmoothedinput);


L_minus_R_humansmoothmyelin_diff = L_humansmoothmyelin.cdata - R_humansmoothmyelin.cdata;
L_minus_R_humansmoothmyelin_diff(L_minus_R_humansmoothmyelin_diff < -0.5) = 0;
L_minus_R_humansmoothmyelin_diff(L_minus_R_humansmoothmyelin_diff > 0.5) = 0;
BiasField_L = L_humansmoothmyelin;
BiasField_R = R_humansmoothmyelin;
L_minus_R_humansmoothmyelin_diff = L_minus_R_humansmoothmyelin_diff ./ 2;
BiasField_L.cdata = L_minus_R_humansmoothmyelin_diff;
BiasField_R.cdata = L_minus_R_humansmoothmyelin_diff *-1;

save(BiasField_L,leftbiasfield);
save(BiasField_R,rightbiasfield);

unix([wb_command ' -metric-smoothing ' leftsurface ' ' leftbiasfield ' ' sigma ' ' leftsmoothedbiasfield ' -roi ' leftinput]);
unix([wb_command ' -metric-smoothing ' rightsurface ' ' rightbiasfield ' ' sigma ' ' rightsmoothedbiasfield ' -roi ' rightinput]);

SmoothBiasField_L = gifti(leftsmoothedbiasfield);
SmoothBiasField_R = gifti(rightsmoothedbiasfield);
L_humanmyelin_corrected = L_humanmyelin;
L_humanmyelin_corrected.cdata = L_humanmyelin.cdata - SmoothBiasField_L.cdata;
save(L_humanmyelin_corrected,leftoutput);
R_humanmyelin_corrected = R_humanmyelin;
R_humanmyelin_corrected.cdata = R_humanmyelin.cdata - SmoothBiasField_R.cdata;
save(R_humanmyelin_corrected,rightoutput);

L_humansmoothmyelin_corrected = L_humansmoothmyelin;
L_humansmoothmyelin_corrected.cdata = L_humansmoothmyelin.cdata - SmoothBiasField_L.cdata;
save(L_humansmoothmyelin_corrected,leftsmoothedoutput);
R_humansmoothmyelin_corrected = R_humansmoothmyelin;
R_humansmoothmyelin_corrected.cdata = R_humansmoothmyelin.cdata - SmoothBiasField_R.cdata;
save(R_humanmyelin_corrected,rightsmoothedoutput);

end

