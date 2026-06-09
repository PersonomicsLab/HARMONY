function [finalmat,fibchoice] = fiber_chooser(varargin)

%Choose which fiber to add to final matrix for processing based on
%which fiber direction gives the greatest number of samples during tracking
    
    %Determine the number of fibers to be processed
    if nargin<1
        numfibers = 4;
    else
        numfibers = varargin{1};
    end
    
    hemispheres = ['L';'R'];
    dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    for h = 1:length(hemispheres(:,1))
        
        h
        %Open first fdt_matrix and initiate output matrices
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface3_Results_pd/'];
        fdt_mat = niigzopen([resultdir '/1/fdt_matrix1']);
        testmat = zeros(length(fdt_mat.img(1,:)),length(fdt_mat.img(:,1)),numfibers);
        testmat(:,:,1) = fdt_mat.img;
        finalmat = zeros(length(fdt_mat.img(1,:)),length(fdt_mat.img(:,1)));
        fibchoice = zeros(length(fdt_mat.img(1,:)),4);
        outputmat = fdt_mat;
        clear fdt_mat
        
        %Open additional fibers and add to test matrix
        for i = 2:numfibers
        
            fdt_mat = niigzopen([resultdir num2str(i) '/fdt_matrix1']);
            testmat(:,:,i) = fdt_mat.img;
            clear fdt_mat
    
        end
    
        %Find which fiber has the greatest number of samples and select that
        %one for the final matrix
        for n = 1:length(finalmat(1,:))
            n
            sums = sum(testmat(n,:,:),2);
            ind = find(sums==max(sums))';
            nummax = length(ind);
            avgchoice = zeros(1,length(finalmat(1,:)));
            
            %No max value
            if max(sums) == 0 
                
                finalmat(n,:) = testmat(n,:,1);
            
            %Equal max value 
            elseif nummax > 1
        
                %Calculate average
                for j = 1:nummax
                    achoice = testmat(n,:,ind(j));
                    avgchoice = avgchoice + achoice; 
                end
                avgchoice = avgchoice/nummax;
                finalmat(n,:) = avgchoice;
            
            %One max value
            else
                
                choice = testmat(n,:,ind);
                finalmat(n,:) = choice;
                fibchoice(n,:) = ind;
                clear ind
                
            end
    
        end
        
        outputmat.img = finalmat;
        
        %Save final matrix and which fiber was chosen
        outputmatname = [resultdir '/cfibfdt_matrix1'];
        niigzsave(outputmat,outputmatname);
        %save(finalmatname,'finalmat');
        fibchoicename = [resultdir '/cfibfdt_matrix1_fibers'];
        save(fibchoicename,'fibchoice');
        
    end
end

        
        
       