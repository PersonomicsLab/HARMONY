function [ output_args ] = DenseConnectomeJobFunction(dir,results)
    
    dir = '/scratch/glasserm/7TDenseConnectomes';
    results = 'fcMRI1';
    sched = findResource();

    job = createJob(sched, 'FileDependencies', {'/media/1TB/Connectome_Project/Preprocessing_Scripts/PBC/DenseConnectomeCreator.m' '/media/1TB/Connectome_Project/Preprocessing_Scripts/PBC/FisherTransform.m' '/media/1TB/Connectome_Project/Preprocessing_Scripts/PBC/niigzsave.m'});
    task = createTask(job,@DenseConnectomeCreator,1,{dir,results});

    submit(job)
    
end

