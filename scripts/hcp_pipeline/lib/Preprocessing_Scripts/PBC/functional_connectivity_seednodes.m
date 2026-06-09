function [fcMRIs] = functional_connectivity_seednodes(dir,hemispheresSTRING,subject,InputName,results)
%Generate functional connectivity maps for all seed ROIs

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
    
    timevol = niigzopen([dir '/data/' InputName]);    
    fcMRI_Mask = niigzopen([dir '/ForFreeSurfer/WholeBrain.' num2str(max(timevol.hdr.dime.pixdim(2:4)))]);
    fcMRI_MaskInd = fcMRI_Mask.img == 1;
    reshapetime = reshape(timevol.img, size(timevol.img, 1) * size(timevol.img, 2) * size(timevol.img, 3), size(timevol.img, 4));
    wholebraintc = single(reshapetime(fcMRI_MaskInd, :)');
    clear reshapetime timevol
    %mask = fcMRI_Mask.img;
    %maskind = find(mask>0);
    %[Xmask Ymask Zmask] = ind2sub(size(mask),maskind);

    
    for h = 1:length(hemispheres(:,1))

        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_' results '_Results'];    
 
        surface = gifti([dir '/ForFreeSurfer/PALS18K/Human.' subject '.' hemispheres(h,:) '.midthickness.18434.coord.gii']);
        nodes = surface.vertices;

        seednodetcs = single(zeros(length(nodes),size(wholebraintc,1)));
        for i = 0:size(wholebraintc,1)-1
            if i <= 9
                ZEROES = '000';
            elseif i >= 10 && i <= 99
                ZEROES = '00';
            elseif i >= 100 && i <= 999
                ZEROES = '0';
            elseif i >= 1000
                ZEROES = '';
            end
            seednodetcsf = gifti([resultdir '/TimeCourses/Vol' ZEROES num2str(i) '.gii']);
            seednodetcs(:,i+1) = single(seednodetcsf.cdata);
        end

        fcMRIs = single(zeros(length(nodes),length(fcMRI_Mask.img(fcMRI_MaskInd))));
        parfor i = 1:length(nodes)
        %for i = 1:length(nodes)
            i
            if i <= 9
                ZEROESII = '0000';
            elseif i >= 10 && i <= 99
                ZEROESII = '000';
            elseif i >= 100 && i <= 999
                ZEROESII = '00';
            elseif i >= 1000 && i <= 9999
                ZEROESII = '0';
            elseif i >= 10000
                ZEROESII = '';
            end

            if  exist([resultdir '/Voxels/' num2str(ZEROESII) num2str(i) '_18434.nii.gz'],'file')
                completednode = niigzopen([resultdir '/Voxels/' num2str(ZEROESII) num2str(i) '_18434']);
                %{
                row = zeros(1,length(maskind));
                for j = 1:length(maskind)
                    row(1,j) = completednode.img(Xmask(j),Ymask(j),Zmask(j));
                end
                fcMRIs(i,:) = row;
                %}
                fcMRIs(i,:) = single(completednode.img(fcMRI_MaskInd)');
            else
                timecourse = seednodetcs(i,:)';
                r = corr(wholebraintc,timecourse);
                z = FisherTransform(r');
                fcMRIs(i,:) = single(z);
                fcMRI = fcMRI_Mask;
                fcMRI.img(fcMRI_MaskInd) = z;
                fcMRIname = [resultdir '/Voxels/' num2str(ZEROESII) num2str(i) '_18434'];
                niigzsave(fcMRI,fcMRIname);

                %Vectorize this loop
                %{
                fcMRI = fcMRI_Mask;
                fcMRI.img = zeros(size(fcMRI.img));
                fcMRI_mat = zeros(1,length(maskind));                            
                for j = 1:length(maskind)

                    timevolcourse = reshape(timevol.img(Xmask(j),Ymask(j),Zmask(j),:),1,length(timevol.img(1,1,1,:)))';
                    r = corr(timecourse,timevolcourse);
                    z = FisherTransform(r);
                    fcMRI.img(Xmask(j),Ymask(j),Zmask(j)) = z;
                    fcMRI_mat(j) = z;

                end                                
                fcMRIs(i,:) = fcMRI_mat;
                %}
                
                %Consider mapping to surface here instead of in shell
                %script
            end            
        end

        fcMRIs_matname = [resultdir '/fcMRI_matrix2_nodes'];
        save(fcMRIs_matname,'fcMRIs','-v7.3');
        

    end
    matlabpool close
end
        
        