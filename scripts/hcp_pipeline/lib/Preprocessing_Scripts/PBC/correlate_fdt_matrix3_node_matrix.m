function [rhomat] = correlate_fdt_matrix3_node_matrix(dir,hemispheresSTRING,pdSTRING,results,indirectiteration)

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
            fdt_mat = load([resultdir '/fdt_matrix' PathDist '_nodes_' num2str(indirectiteration) '.mat']);
            mat = single(fdt_mat.fdt_node_mat)';
            %fdt_mat = gifti([resultdir '/fdt_matrix' PathDist '_nodes.mat']);
            %mat = single(fdt_mat.cdata);
            clear fdt_mat
            rhomatname = [resultdir '/fdt_matrix' PathDist '_nodes_' num2str(indirectiteration) '_rho'];
            [rhomat] = single(corrcoef(mat)); %standard correlation
            %[rhomat] = single(partialcorrcoef(mat,mean(mat,2))); %partial correlation correcting for mean connection density
            save(rhomatname,'rhomat','-v7.3');
            %rhomat = gifti(rhomat);
            %save(rhomat,rhomatname,'GZipBase64Binary');
            metric = gifti([dir '/ForFreeSurfer/PALS18K/' hemisphere '.Gifti.gii']);
            if not(exist([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_CorrMetrics' PathDist],'dir'))
                mkdir([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_CorrMetrics' PathDist]);
            else 
                unix(['rm -r ' dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_CorrMetrics' PathDist]);
                mkdir([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_CorrMetrics' PathDist]);
            end

            parfor i = 1:length(rhomat)
                %i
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

                pfmetric = metric;
                pfmetric.cdata = rhomat(i,:)';
                giftimetricsave(pfmetric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_CorrMetrics' PathDist '/' num2str(ZEROES) num2str(i) '_18434'],[num2str(ZEROES) num2str(i)]);

                %save(metric,[resultdir '/CorrMetrics' PathDist '/' num2str(ZEROES)  num2str(i) '.gii'],'GZipBase64Binary');
                %unix(['mv ' resultdir '/CorrMetrics' PathDist '/'  num2str(ZEROES)  num2str(i) '.gii ' resultdir '/CorrMetrics' PathDist '/' num2str(ZEROES) num2str(i) '_18434.metric']);
                %unix(['caret_command -metric-set-column-name ' resultdir '/CorrMetrics' PathDist '/' num2str(ZEROES) num2str(i) '_18434.metric 1 ' num2str(ZEROES) num2str(i)]); 
            end
            clear mat rhomat
        end
    end
    matlabpool close
end
