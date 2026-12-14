nohup caffeinate -i nice -n 15 env \              
    OMP_NUM_THREADS=2 \
    VECLIB_MAXIMUM_THREADS=2 \
    OPENBLAS_NUM_THREADS=2 \
    PYTHONUNBUFFERED=1 \
    uv run boltz predict results/boltz_analysis/inputs/ \
    --model boltz2 \
    --accelerator mps \
    --devices 1 \
    --num_workers 2 \
    --preprocessing-threads 2 \
    --max_parallel_samples 3 \
    --sampling_steps_affinity 200 \
    --diffusion_samples_affinity 5 \
    --no_kernels \
    --use_potentials \
    --seed 42 \
    --out_dir results/boltz_analysis/batch_results_potentials/ \
    >> results/boltz_analysis/batch_resume.log 2>&1 \
    < /dev/null &