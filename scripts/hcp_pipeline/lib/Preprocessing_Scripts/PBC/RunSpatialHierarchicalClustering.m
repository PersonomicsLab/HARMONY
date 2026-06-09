function [ output_args ] = RunSpatialHierarchicalClustering(pconnbasename,wbcommand)

pconn = ciftiopen([pconnbasename '.pconn.nii'],wbcommand);

[reorder linkages] = nets_hierarchy(double(pconn.cdata),double(pconn.cdata),[1:1:length(pconn.cdata)],'');

dlmwrite([pconnbasename '.txt'],reorder,' ');

end

