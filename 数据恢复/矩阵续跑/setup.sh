set -eu
cd /workspace/recovery
export HOME=$PWD MAMBA_ROOT_PREFIX=$PWD/mamba
while read repo commit; do
 name=${repo##*/}
 if ! test -d "$name";then git clone --no-checkout "https://github.com/$repo.git" "$name"; git -C "$name" checkout --detach "$commit";fi
 test "$(git -C "$name" rev-parse HEAD)" = "$commit"
done <code/revisions
if ! test -x micromamba;then curl -fsSL https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64 -o micromamba;chmod +x micromamba;fi
if ! test -x r/bin/Rscript; then ./micromamba create -y -p "$PWD/r" -c conda-forge r-base=4.4 r-seurat=4.4 r-seuratobject=5.0.2 r-penalized r-doparallel r-foreach r-kernlab r-rsvd r-mass r-rcpparmadillo r-fnn r-irlba gxx_linux-64 make;fi
python -m venv --system-site-packages py
py/bin/python -m pip install numpy==1.26.4 pandas==2.2.3 scikit-learn==1.5.2 scipy==1.13.1 scanpy==1.10.4 leidenalg tensorflow-cpu==2.18.1
py/bin/python -m pip install --no-deps tf-keras==2.18.0
sed -i 's/_SEED_GENERATOR.generator.randint(1, 1e9)/_SEED_GENERATOR.generator.randint(1, 1000000000)/' py/lib/python3.12/site-packages/tf_keras/src/backend.py
py/bin/python -m pip install torch==2.8.0+cpu --extra-index-url https://download.pytorch.org/whl/cpu
py/bin/python -m pip install magic-impute scprep==1.1.0 gensim qnorm smart_open 'setuptools<81'
py/bin/python -m pip install --no-deps node2vec
cp code/process.R .

PATH="$PWD/r/bin:$PATH" r/bin/R CMD INSTALL --no-docs --no-multiarch DrImpute
