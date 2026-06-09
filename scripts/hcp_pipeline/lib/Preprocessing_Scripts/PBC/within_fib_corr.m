function [fdt_corr fdt_pval] = within_fib_corr(varargin)
%Find correlations between connectivity distributions from each fiber
%orientation
    
    hemispheres = ['L';'R'];
    dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    %for h = 1:length(hemispheres(:,1))
    for h = 1
        
        %Read in fdt matrices for each fiber orientation
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd'];
        %fdt_fib1 = niigzopen([resultdir '/1/newfdt_matrix2_pretrans']);
        %fdt_fib2 = niigzopen([resultdir '/2/newfdt_matrix2_pretrans']);
        %fdt_fib3 = niigzopen([resultdir '/3/newfdt_matrix2_pretrans']);
        %fdt_fib4 = niigzopen([resultdir '/4/newfdt_matrix2_pretrans']);
        
        fdt_fib1 = load([resultdir '/1/newfdt_matrix2_pretrans']);
        fdt_fib2 = load([resultdir '/2/newfdt_matrix2_pretrans']);
        fdt_fib3 = load([resultdir '/3/newfdt_matrix2_pretrans']);
        fdt_fib4 = load([resultdir '/4/newfdt_matrix2_pretrans']);
        
        %Move fiber orientations for each voxel into one matrix
        %fdt_all = zeros(length(fdt_fib1.newfdt.img(1,:)),4,length(fdt_fib1.newfdt.img(:,1)));
        %for i = 1:length(fdt_fib1.newfdt.img(:,1))
        %    fdt_all(:,1,i) = fdt_fib1.newfdt.img(i,:)';
        %    fdt_all(:,2,i) = fdt_fib2.newfdt.img(i,:)';
        %    fdt_all(:,3,i) = fdt_fib3.newfdt.img(i,:)';
        %    fdt_all(:,4,i) = fdt_fib4.newfdt.img(i,:)';
        %end
        
        %clear fdt_fib1 fdt_fib2 fdt_fib3 fdt_fib4
        
        %Calculate correlation of fiber orientations to each other
        fdt_corr = zeros(4,4,length(fdt_fib1.newfdt.img(:,1)));
        fdt_pval = zeros(4,4,length(fdt_fib1.newfdt.img(:,1)));
        for n = 1:length(fdt_fib1.newfdt.img(:,1))
            n
            fdt_fiball(:,1:4) = [fdt_fib1.newfdt.img(n,:);fdt_fib2.newfdt.img(n,:);fdt_fib3.newfdt.img(n,:);fdt_fib4.newfdt.img(n,:)]';
            [fdt_corr(:,:,n) fdt_pval(:,:,n)] = corrcoef(double(fdt_fiball));
            clear fdt_fiball
        end
       
    end

end
