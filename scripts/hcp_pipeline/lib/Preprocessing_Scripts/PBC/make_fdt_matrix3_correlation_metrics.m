function [ output_args ] = make_fdt_matrix3_correlation_metrics(dir,hemispheresSTRING,results)
%Write out gifti metrics of fcMRI node correlations

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    for h = 1:length(hemispheres(:,1))
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_' results '_Results'];
        fdt_mat_rho = load([resultdir '/fdt_matrix3_nodes_rho']);
        metric = gifti([dir '/ForFreeSurfer/PALS18K/' hemispheres(h,:) '.Gifti.gii']);
        if not(exist([dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_' results '_Results/CorrMetrics'],'dir'))
            mkdir([dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_' results '_Results/CorrMetrics']);
        end

        for i = 1:length(fdt_mat_rho.rhomat)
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

            metric.cdata = fdt_mat_rho.rhomat(i,:)';
            save(metric,[resultdir '/CorrMetrics/' num2str(ZEROES)  num2str(i) '.gii'],'Base64Binary');
            unix(['mv ' resultdir '/CorrMetrics/'  num2str(ZEROES)  num2str(i) '.gii ' resultdir '/CorrMetrics/' num2str(ZEROES) num2str(i) '_18434.metric']);
            unix(['caret_command -metric-set-column-name ' resultdir '/CorrMetrics/' num2str(ZEROES) num2str(i) '_18434.metric 1 ' num2str(ZEROES) num2str(i)]); 
        end        
    end
end

