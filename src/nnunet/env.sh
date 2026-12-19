# Source this before any nnUNetv2_* command:  source src/nnunet/env.sh     (works on the PC and on deep)
if [[ -d /home/admin/ssd/Cancer-Detection-v2 ]]; then          # deep
  export NNUNET_ROOT=/home/admin/ssd/Cancer-Detection-v2/nnUNetv2
  _VENV=/home/admin/ssd/Cancer-Detection-v2/.venv
  export CUDA_DEVICE_ORDER=PCI_BUS_ID                          # CUDA ids == nvidia-smi ids (0,1 = 2080 Ti; 2,3 = 1080 Ti)
  export nnUNet_n_proc_DA=${nnUNet_n_proc_DA:-5}               # per run; 6c/12t CPU shared by 2 runs
else                                                           # PC (WSL)
  export NNUNET_ROOT=/home/rahuldeb5/models/Cancer-Detection-v2/nnUNetv2
  _VENV=/home/rahuldeb5/Cancer-Detection-v2/.venv
  export nnUNet_n_proc_DA=${nnUNet_n_proc_DA:-6}
fi
export nnUNet_raw=$NNUNET_ROOT/nnUNet_raw
export nnUNet_preprocessed=$NNUNET_ROOT/nnUNet_preprocessed
export nnUNet_results=$NNUNET_ROOT/nnUNet_results
export nnUNet_def_n_proc=${nnUNet_def_n_proc:-2}               # export / resampling workers (default 8 OOMs on large scans)
export nnUNet_compile=${nnUNet_compile:-f}                     # no C compiler in WSL; train_on_gpu.sh turns it on for the 2080 Tis
export nnUNet_save_every=${nnUNet_save_every:-10}
source $_VENV/bin/activate
