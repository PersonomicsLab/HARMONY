function [ ] = calculate_matrix3_grad_std(dir,hemispheresSTRING,pdSTRING,results,indirectiteration)

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    switch pdSTRING
        case '3 3_pd'
            PD = {'3';'3_pd'};
        case '3'
            PD = {'3'};
        case '3_pd'
            PD = {'3_pd'};
    end

    if matlabpool('size') == 0  
        matlabpool open
    end   
    for h = 1:length(hemispheres(:,1))
        for pd = 1:length(PD(:,1))
            hemisphere = hemispheres(h,:);
            PathDist = char(PD(pd,:));
            resultdir = [dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results'];
            meanGrad = gifti([resultdir '/' num2str(indirectiteration) '_AllGradsAvg' PathDist '.metric']);
            Grads = single(zeros(length(meanGrad.cdata),length(meanGrad.cdata)));
            parfor i=1:length(meanGrad.cdata)
                if i <= 9
                    ZEROES = '0000';
                elseif i >= 10 && i <= 99
                    ZEROES = '000';
                elseif i >= 100 && i <= 999
                    ZEROES = '00';
                elseif i >= 1000 && i <= 9999
                    ZEROES = '0';
                elseif i >= 10000
                    ZEROES = '';
                end
                grad = gifti([resultdir '/' num2str(indirectiteration) '_GradMetrics' PathDist '/' ZEROES num2str(i) '_18434.metric']);
                Grads(:,i) = grad.cdata;
            end
            stdGrad = std(Grads)';
            giftimetricsave(gifti(stdGrad),[resultdir '/' num2str(indirectiteration) '_AllGradsStd' PathDist],[num2str(indirectiteration) '_DiffusionGradsStd' PathDist]);
        end
    end
    matlabpool close
end
