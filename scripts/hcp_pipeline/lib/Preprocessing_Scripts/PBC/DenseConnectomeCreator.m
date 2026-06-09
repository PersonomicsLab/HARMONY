function [time] = DenseConnectomeCreator(dir,results)
    tic
    addpath(genpath('/home/glasserm/matlab'));
    maxNumCompThreads(64);

    tcs = load([dir '/' results '_tcs']);
    dims = load([dir '/' results '_dims']);

    zmat = FisherTransform(corrcoef(tcs.allgreymattertcs'));
    zmat(isnan(zmat)) = 0;

    count = 0;
    fid = fopen([dir '/' results '.txt'],'w');
    STRING='<CIFTI Version="1.0"';
    fprintf(fid,'%s\n',STRING);
    STRING='    NumberOfMatrices="1">';
    fprintf(fid,'%s\n',STRING);
    STRING='    <Matrix>';
    fprintf(fid,'%s\n',STRING);
    STRING=['        <Volume VolumeDimensions="' num2str(dims.AtlasFile.hdr.dime.dim(2)) ',' num2str(dims.AtlasFile.hdr.dime.dim(3)) ',' num2str(dims.AtlasFile.hdr.dime.dim(4)) '">'];
    fprintf(fid,'%s\n',STRING);
    STRING='                <TransformationMatrixVoxelIndicesIJKtoXYZ';
    fprintf(fid,'%s\n',STRING);
    STRING='                    DataSpace="NIFTI_XFORM_SCANNER_ANAT"';
    fprintf(fid,'%s\n',STRING);
    STRING='                    TransformedSpace="NIFTI_XFORM_MNI_152"';
    fprintf(fid,'%s\n',STRING);
    STRING='                    UnitsXYZ="NIFTI_UNITS_MM">';
    fprintf(fid,'%s\n',STRING);
    STRING='                    ';
    fprintf(fid,'%s\n',STRING);
    STRING=['                    ' num2str(dims.AtlasFile.hdr.hist.srow_x(1)) '  ' num2str(dims.AtlasFile.hdr.hist.srow_x(2)) '  ' num2str(dims.AtlasFile.hdr.hist.srow_x(3)) '  ' num2str(dims.AtlasFile.hdr.hist.srow_x(4))];
    fprintf(fid,'%s\n',STRING);
    STRING=['                    ' num2str(dims.AtlasFile.hdr.hist.srow_y(1)) '  ' num2str(dims.AtlasFile.hdr.hist.srow_y(2)) '  ' num2str(dims.AtlasFile.hdr.hist.srow_y(3)) '  ' num2str(dims.AtlasFile.hdr.hist.srow_y(4))];
    fprintf(fid,'%s\n',STRING);
    STRING=['                    ' num2str(dims.AtlasFile.hdr.hist.srow_z(1)) '  ' num2str(dims.AtlasFile.hdr.hist.srow_z(2)) '  ' num2str(dims.AtlasFile.hdr.hist.srow_z(3)) '  ' num2str(dims.AtlasFile.hdr.hist.srow_z(4))];
    fprintf(fid,'%s\n',STRING);
    STRING=['                    ' num2str(0) '  ' num2str(0) '  ' num2str(0) '  ' num2str(1)];
    fprintf(fid,'%s\n',STRING);
    STRING='                    ';
    fprintf(fid,'%s\n',STRING);
    STRING='                </TransformationMatrixVoxelIndicesIJKtoXYZ>';
    fprintf(fid,'%s\n',STRING);
    STRING='        </Volume>';
    fprintf(fid,'%s\n',STRING);
    STRING='        <MatrixIndicesMap AppliesToMatrixDimension="0,1"';
    fprintf(fid,'%s\n',STRING);
    STRING='            IndicesMapToDataType="CIFTI_INDEX_TYPE_BRAIN_MODELS">';
    fprintf(fid,'%s\n',STRING);
    STRING=['            <BrainModel IndexOffset="' num2str(count) '"'];
    fprintf(fid,'%s\n',STRING);
    STRING=['                IndexCount="' num2str(length(dims.nodes)) '"'];
    fprintf(fid,'%s\n',STRING);
    STRING='                ModelType="CIFTI_MODEL_TYPE_SURFACE"';
    fprintf(fid,'%s\n',STRING);
    STRING='                BrainStructure="CIFTI_STRUCTURE_CORTEX_LEFT"';
    fprintf(fid,'%s\n',STRING);
    STRING=['                SurfaceNumberOfNodes="' num2str(length(dims.nodes)) '">'];
    fprintf(fid,'%s\n',STRING);
    STRING='           </BrainModel>';
    fprintf(fid,'%s\n',STRING);
    count = count + length(dims.nodes);
    for s = 1:length(dims.subcorticalCells)
        STRING=['           <BrainModel IndexOffset="' num2str(count) '"'];
        fprintf(fid,'%s\n',STRING);
        STRING=['                IndexCount="' num2str(length(dims.LeftAtlasCoordsIJK{s})) '"'];
        fprintf(fid,'%s\n',STRING);
        STRING='                ModelType="CIFTI_MODEL_TYPE_VOXELS"';
        fprintf(fid,'%s\n',STRING);
        STRING=['                BrainStructure="' char(dims.CIFTILabelsLeft{s}) '">'];
        fprintf(fid,'%s\n',STRING);
        STRING='                <VoxelIndicesIJK>';
        fprintf(fid,'%s\n',STRING);
        for i = 1:length(dims.LeftAtlasCoordsIJK{s})
            STRING=['                    ' num2str(dims.LeftAtlasCoordsIJK{s}(i,1)-1) '	' num2str(dims.LeftAtlasCoordsIJK{s}(i,2)-1) '	' num2str(dims.LeftAtlasCoordsIJK{s}(i,3)-1)];
            fprintf(fid,'%s\n',STRING);
        end
        STRING='                </VoxelIndicesIJK>';
        fprintf(fid,'%s\n',STRING);
        STRING='           </BrainModel>';
        fprintf(fid,'%s\n',STRING);
        count = count + length(dims.LeftAtlasCoordsIJK{s});
    end
    STRING=['            <BrainModel IndexOffset="' num2str(count) '"'];
    fprintf(fid,'%s\n',STRING);
    STRING=['                IndexCount="' num2str(length(dims.nodes)) '"'];
    fprintf(fid,'%s\n',STRING);
    STRING='                ModelType="CIFTI_MODEL_TYPE_SURFACE"';
    fprintf(fid,'%s\n',STRING);
    STRING='                BrainStructure="CIFTI_STRUCTURE_CORTEX_RIGHT"';
    fprintf(fid,'%s\n',STRING);
    STRING=['                SurfaceNumberOfNodes="' num2str(length(dims.nodes)) '">'];
    fprintf(fid,'%s\n',STRING);
    STRING='           </BrainModel>';
    fprintf(fid,'%s\n',STRING);
    count = count + length(dims.nodes);
    for s = 1:length(dims.subcorticalCells)
        STRING=['           <BrainModel IndexOffset="' num2str(count) '"'];
        fprintf(fid,'%s\n',STRING);
        STRING=['                IndexCount="' num2str(length(dims.RightAtlasCoordsIJK{s})) '"'];
        fprintf(fid,'%s\n',STRING);
        STRING='                ModelType="CIFTI_MODEL_TYPE_VOXELS"';
        fprintf(fid,'%s\n',STRING);
        STRING=['                BrainStructure="' char(dims.CIFTILabelsRight{s}) '">'];
        fprintf(fid,'%s\n',STRING);
        STRING='                <VoxelIndicesIJK>';
        fprintf(fid,'%s\n',STRING);
        for i = 1:length(dims.RightAtlasCoordsIJK{s})
            STRING=['                    ' num2str(dims.RightAtlasCoordsIJK{s}(i,1)-1) '	' num2str(dims.RightAtlasCoordsIJK{s}(i,2)-1) '	' num2str(dims.RightAtlasCoordsIJK{s}(i,3)-1)];
            fprintf(fid,'%s\n',STRING);
        end
        STRING='               </VoxelIndicesIJK>';
        fprintf(fid,'%s\n',STRING);
        STRING='            </BrainModel>';
        fprintf(fid,'%s\n',STRING);
        count = count + length(dims.RightAtlasCoordsIJK{s});
    end
    STRING='        </MatrixIndicesMap>';
    fprintf(fid,'%s\n',STRING);
    STRING='    </Matrix>';
    fprintf(fid,'%s\n',STRING);
    STRING='</CIFTI>';
    fprintf(fid,'%s\n',STRING);
    fclose(fid);

    save(gifti(zmat),[dir '/' results],'ExternalFileBinary');

    unix(['/home/glasserm/caret_command6/bin_linux64/caret6_command -gifti-to-cifti ' dir '/' results '.gii ' dir '/' results '.dconn.nii NIFTI_INTENT_CONNECTIVITY_DENSE -cifti-header ' dir '/' results '.txt'])
    
    rhomat = corrcoef(zmat(1:length(dims.nodes),:)');
    rhomat(isnan(rhomat)) = 0;
    save(gifti(rhomat),[dir '/' results '/L_Surface_corrs'],'ExternalFileBinary');
 
    rhomat = corrcoef(zmat(length(dims.nodes) + dims.leftsubcorticallength + 1:length(dims.nodes) + dims.leftsubcorticallength + length(dims.nodes),:)');
    rhomat(isnan(rhomat)) = 0;
    save(gifti(rhomat),[dir '/' results '/R_Surface_corrs'],'ExternalFileBinary');

    countL = length(dims.nodes) + 1;
    countR = length(dims.nodes) + dims.leftsubcorticallength + length(dims.nodes) + 1;
    AtlasFileL = dims.AtlasFile;
    AtlasFileR = dims.AtlasFile;
    for s = 1:length(dims.subcorticalCells)
        AtlasFileL.img = single(zeros(size(AtlasFileL.img)));
        AtlasFileR.img = single(zeros(size(AtlasFileR.img)));
        AtlasFileL.hdr.dime.dim(5) = length(dims.LeftAtlasCoordsIJK{s});
        AtlasFileR.hdr.dime.dim(5) = length(dims.RightAtlasCoordsIJK{s});
        rhomatL = corrcoef(zmat(countL:(length(dims.LeftAtlasCoordsIJK{s})+countL),:)');
        rhomatL(isnan(rhomatL)) = 0;
        rhomatR = corrcoef(zmat(countR:(length(dims.RightAtlasCoordsIJK{s})+countR),:)');
        rhomatR(isnan(rhomatR)) = 0;
        countL = countL + length(dims.LeftAtlasCoordsIJK{s});
        countR = countR + length(dims.RightAtlasCoordsIJK{s});
        for i = 1:length(dims.LeftAtlasCoordsIJK{s})
            AtlasFileL.img(dims.LeftAtlasLInd{s}) = rhomatL(i,:); 
        end
        for i = 1:length(dims.RightAtlasCoordsIJK{s})
        	AtlasFileR.img(dims.RightAtlasLInd{s}) = rhomatR(i,:);            
        end
        niigzsave(AtlasFileL,[dir '/' results '/L_' dims.subcorticalCells{s} '_corrs'])
        niigzsave(AtlasFileR,[dir '/' results '/R_' dims.subcorticalCells{s} '_corrs'])
    end
    time = toc;
end

