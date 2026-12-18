# CataPro patches

Two changes were needed to run CataPro on CPU at the scale of this study.
Neither touches the model or its weights. Both have been reported to the author.

## catapro_act_model.patch

`ActivityModel.__init__` builds its inner `KcatModel` and `KmModel` without
passing `device`, so they fall back to the constructor default `"cuda:0"`.
The `-device cpu` flag therefore never reaches them and the run fails on a
machine without CUDA with `Torch not compiled with CUDA enabled`.

## catapro_utils.patch

`Seq_to_vec` averages the residue embeddings with three nested Python loops,
one per sequence, per embedding dimension and per residue. At 8,752 sequences
of a few hundred residues each that is billions of interpreter steps. The patch
replaces the loops with the equivalent `numpy` mean.

The two versions were checked against each other on the sample input
distributed with CataPro: the output files are identical byte for byte.

## Applying them

    cd /path/to/CataPro
    patch -p1 < patches/catapro_act_model.patch
    patch -p1 < patches/catapro_utils.patch

Pin `transformers<5`: `Seq_to_vec` calls `batch_encode_plus`, which was
removed in version 5.
