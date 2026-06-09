function [ output_args ] = make_fcMRI_correlation_metrics(dir,hemispheresSTRING,results)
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
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];
        fdt_mat_rho = load([resultdir '/fcMRI_matrix2_nodes_rho.mat']);
        nodevoxelcoords = load([resultdir '/fcMRI_matrix2_nodes_coords']);
        %metric = gifti([dir '/ForFreeSurfer/PALS18K/Human.' subject '.' hemispheres(h,:) '.18434.shape.gii']);
        metric = gifti([dir '/ForFreeSurfer/PALS18K/' hemispheres(h,:) '.Gifti.gii']);
        %save(metric,[dir '/ForFreeSurfer/PALS18K/' hemispheres(h,:) '.Gifti.out.gii'],'Base64Binary')
        %unix(['mv ' dir '/ForFreeSurfer/PALS18K/' hemispheres(h,:) '.Gifti.out.gii ' dir '/ForFreeSurfer/PALS18K/' hemispheres(h,:) '.Gifti.out.metric']);
        %metricout = gifti([dir '/ForFreeSurfer/PALS18K/' hemispheres(h,:) '.Gifti.out.metric']);
        for i = 1:length(nodevoxelcoords.nodevoxelcoords)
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
            save(metric,[resultdir '/CorrMetrics/' num2str(ZEROES)  num2str(i) '_Voxel_' num2str(nodevoxelcoords.nodevoxelcoords(i,1)) '_' num2str(nodevoxelcoords.nodevoxelcoords(i,2)) '_' num2str(nodevoxelcoords.nodevoxelcoords(i,3)) '.gii'],'Base64Binary');
            unix(['mv ' resultdir '/CorrMetrics/'  num2str(ZEROES)  num2str(i) '_Voxel_' num2str(nodevoxelcoords.nodevoxelcoords(i,1)) '_' num2str(nodevoxelcoords.nodevoxelcoords(i,2)) '_' num2str(nodevoxelcoords.nodevoxelcoords(i,3)) '.gii ' resultdir '/CorrMetrics/' num2str(ZEROES) num2str(i) '_Voxel_' num2str(nodevoxelcoords.nodevoxelcoords(i,1)) '_' num2str(nodevoxelcoords.nodevoxelcoords(i,2)) '_' num2str(nodevoxelcoords.nodevoxelcoords(i,3)) '.metric']);
            unix(['caret_command -metric-set-column-name ' resultdir '/CorrMetrics/' num2str(ZEROES) num2str(i) '_Voxel_' num2str(nodevoxelcoords.nodevoxelcoords(i,1)) '_' num2str(nodevoxelcoords.nodevoxelcoords(i,2)) '_' num2str(nodevoxelcoords.nodevoxelcoords(i,3)) '.metric 1 ' num2str(ZEROES) num2str(i) '_Voxel_' num2str(nodevoxelcoords.nodevoxelcoords(i,1)) '_' num2str(nodevoxelcoords.nodevoxelcoords(i,2)) '_' num2str(nodevoxelcoords.nodevoxelcoords(i,3))]); 
        end        
    end
end

