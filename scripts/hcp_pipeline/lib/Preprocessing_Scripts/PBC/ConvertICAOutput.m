function [ output_args ] = ConvertICAOutput(dir,hemispheresSTRING,results,indirectiteration,numcomponents)
%Convert ICA output to Metrics

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    if matlabpool('size') == 0
        matlabpool open
    end

    for h = 1:length(hemispheres(:,1))
        hemisphere = hemispheres(h,:);
        resultdir = [dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results'];
        ICAdir = [resultdir '/' num2str(indirectiteration) '_ica_d' num2str(numcomponents)];
        ICA = niigzopen([ICAdir '/melodic_IC']);
        
        for i = 1:numcomponents
            if i <= 9
                ZEROES = '00';
            elseif i >= 10 && i <= 99
                ZEROES = '0';
            elseif i >= 100
                ZEROES = '';
            end
            giftimetricsave(gifti(ICA.img(:,i)),[ICAdir '/Metrics/ICA' ZEROES num2str(i)],['ICA' ZEROES num2str(i)]);
        end
    end
    matlabpool close
end

