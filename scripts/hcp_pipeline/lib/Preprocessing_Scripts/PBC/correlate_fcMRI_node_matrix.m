function [rhomat] = correlate_fcMRI_node_matrix(dir,hemispheresSTRING,results)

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
        %Read in subject directory and fdt coordinates
        resultdir = [dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results'];
        
             
        %Read in matrix to be correlated
        fdt_mat = load([resultdir '/fcMRI_matrix2_nodes.mat']);
        mat = single(fdt_mat.fcMRIs)';
        clear fdt_mat
        rhomatname =[resultdir '/fcMRI_matrix2_nodes_rho'];
        [rhomat] = corrcoef(mat);
        clear mat
        %Save correlation matrix 
        save(rhomatname,'rhomat','-v7.3');
        metric = gifti([dir '/ForFreeSurfer/PALS18K/' hemisphere '.Gifti.gii']);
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
            giftimetricsave(pfmetric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/CorrMetrics/' num2str(ZEROES) num2str(i) '_18434'],[num2str(ZEROES) num2str(i)]);
            %save(metric,[resultdir '/CorrMetrics/' num2str(ZEROES) num2str(i) '.gii'],'GZipBase64Binary');
            %unix(['mv ' resultdir '/CorrMetrics/' num2str(ZEROES) num2str(i) '.gii ' resultdir '/CorrMetrics/' num2str(ZEROES) num2str(i) '_18434.metric']);
            %unix(['caret_command -metric-set-column-name ' resultdir '/CorrMetrics/' num2str(ZEROES) num2str(i) '_18434.metric 1 ' num2str(ZEROES) num2str(i)]); 
        end        
        clear rhomat rhomatname
    end
    matlabpool close
end
