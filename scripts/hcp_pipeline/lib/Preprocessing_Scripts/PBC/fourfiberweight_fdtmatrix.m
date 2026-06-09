function [fdt_mat1_weighted,fdt_mat2_weighted] = fourfiberweight_fdtmatrix(varargin)
%Create weighted four fiber matrix
    
   %Read in fdt coordinates 
    dir = '/media/750GB/Pittsburgh_Competition/Subject1';
    resultdir = [dir '/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface3_Results'];
    coords = niigzopen([resultdir '/coords_for_fdt_matrix1']);
    %tract_coords = niigzopen('tract_space_coords_for_fdt_matrix2');
    X = coords.img(:,1)+1;
    Y = coords.img(:,2)+1;
    Z = coords.img(:,3)+1;
    %Xtract = tract_coords.img(:,1);
    %Ytract = tract_coords.img(:,2);
    %Ztract = tract_coords.img(:,3);
        

 %Read in first fiber fdt matrix and weighting
    fdt_mat1_fib1 = niigzopen([resultdir '/1/fdt_matrix1']);
    mat1_fib1 = fdt_mat1_fib1.img;
    fdt_mat2_fib1 = niigzopen([resultdir '/1/fdt_matrix2']);
    mat2_fib1 = fdt_mat2_fib1.img;
    fib1weight = niigzopen([dir '/data.bedpostX/mean_f1samples']);
    
    %Initiate merged fiber matrix 
    fdt_mat1_weighted = zeros(size(mat1_fib1));
    fdt_mat2_weighted = zeros(size(mat2_fib1));
    
    %Weight first fiber
    for i=1:length(coords.img)
        mat1_fib1(i,:) = mat1_fib1(i,:)*fib1weight(X(i),Y(i),Z(i));
        mat2_fib1(i,:) = mat2_fib1(i,:)*fib1weight(X(i),Y(i),Z(i));
    end
    
   %Add first fiber to fiber matrix
    fdt_mat1_weighted = fdt_mat1_weighted + mat1_fib1;
    fdt_mat2_weighted = fdt_mat2_weighted + mat2_fib1;
    
    clear fdt_mat1_fib1 mat1_fib1 fdt_mat2_fib1 mat2_fib1 fib1weight
    
    
 %Read in second fiber fdt matrix and weighting
    fdt_mat1_fib2 = niigzopen([resultdir '/2/fdt_matrix1']);
    mat1_fib2 = fdt_mat1_fib2.img;
    fdt_mat2_fib2 = niigzopen([resultdir '/2/fdt_matrix2']);
    mat2_fib2 = fdt_mat2_fib2.img;
    fib2weight = niigzopen([dir '/data.bedpostX/mean_f2samples']);
    
    %Weight second fiber
    for i=1:length(coords.img)
        mat1_fib2(i,:) = mat1_fib2(i,:)*fib2weight(X(i),Y(i),Z(i));
        mat2_fib2(i,:) = mat2_fib2(i,:)*fib2weight(X(i),Y(i),Z(i));
    end
    
    %Add second fiber to fiber matrix
    fdt_mat1_weighted = fdt_mat1_weighted + mat1_fib2;
    fdt_mat2_weighted = fdt_mat2_weighted + mat2_fib2;
     
    clear fdt_mat1_fib2 mat1_fib2 fdt_mat2_fib2 mat2_fib2 fib2weight
    
 %Read in third fiber fdt matrix and weighting
    fdt_mat1_fib3 = niigzopen([resultdir '/3/fdt_matrix1']);
    mat1_fib3 = fdt_mat1_fib3.img;
    fdt_mat2_fib3 = niigzopen([resultdir '/3/fdt_matrix2']);
    mat2_fib3 = fdt_mat2_fib3.img;
    fib3weight = niigzopen([dir '/data.bedpostX/mean_f3samples']);
    
    %Weight third fiber
    for i=1:length(coords.img)
        mat1_fib3(i,:) = mat1_fib3(i,:)*fib3weight(X(i),Y(i),Z(i));
        mat2_fib3(i,:) = mat2_fib3(i,:)*fib3weight(X(i),Y(i),Z(i));
    end

    %Add third fiber to fiber matrix
    fdt_mat1_weighted = fdt_mat1_weighted + mat1_fib3;
    fdt_mat2_weighted = fdt_mat2_weighted + mat2_fib3;
    
    clear fdt_mat1_fib3 mat1_fib3 fdt_mat2_fib3 mat2_fib3 fib3weight
    
 %Read in fourth fiber fdt matrix and weighting
    fdt_mat1_fib4 = niigzopen([resultdir '/4/fdt_matrix1']);
    mat1_fib4 = fdt_mat1_fib4.img;
    fdt_mat2_fib4 = niigzopen([resultdir '/4/fdt_matrix2']);
    mat2_fib4 = fdt_mat2_fib4.img;
    fib4weight = niigzopen([dir '/data.bedpostX/mean_f4samples']);
    
    %Weight fourth fiber
    for i=1:length(coords.img)
        mat1_fib4(i,:) = mat1_fib4(i,:)*fib4weight(X(i),Y(i),Z(i));
        mat2_fib4(i,:) = mat2_fib4(i,:)*fib4weight(X(i),Y(i),Z(i));
    end
    
    %Add fourth fiber to fiber matrix
    fdt_mat1_weighted = fdt_mat1_weighted + mat1_fib4;
    fdt_mat2_weighted = fdt_mat2_weighted + mat2_fib4;
    
        
 %Prepare fdt header and save nifti
    fdt_matrix1_weighted = fdt_mat1_fib4;
    matrix1_weight_name = 'fdt_matrix1_weighted';
    fdt_matrix1_weighted.img = fdt_mat1_weighted;
    niigzsave(fdt_matrix1_weighted, matrix1_weight_name);
    
    fdt_matrix2_weighted = fdt_mat2_fib4;
    matrix2_weight_name = 'fdt_matrix2_weighted';
    fdt_matrix2_weighted.img = fdt_mat2_weighted;
    niigzsave(fdt_matrix2_weighted, matrix2_weight_name);
        
     
end
