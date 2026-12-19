function [here,root,src,ax]=mechanism_setup
root=setup_qtbtnnr(true);here=fullfile(root,'results','controlled');
if ~exist(here,'dir'),mkdir(here);end
src=fullfile(root,'data');maxNumCompThreads(1);
mu=quaternion(1/sqrt(3),1/sqrt(3),1/sqrt(3));
alpha=quaternion(1/sqrt(2),-1/sqrt(2),0);ax=[mu alpha vector(mu*alpha)];
end
