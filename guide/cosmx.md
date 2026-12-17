# Register a CosMx lung cancer field

Use the [NanoString FFPE NSCLC collection](https://squidpy.scverse.org/en/stable/notebooks/tutorials/tutorial_nanostring.html), Lung5 replicate 2. We need the complete first two fields of the count table. Only the leading 25 MB are requested. Verify their cell keys against the complete metadata before use.

![Lung5 field 1 fluorescence composite](_static/cosmx_real-0.png)

## Check label registration

The original field coordinates have the opposite vertical direction from the raster. The image and mask must have identical shapes. Cell zero represents background.

Flip the vertical coordinate with `height - 1 - y`. Of 2,304 centroids, 2,302 fall inside the corresponding cell label. Match 2,302 query cells against 3,664 reference cells after RNA filtering.

## Map between different fields

Reference cells come from FOV 2. The first field is evaluated using withheld EPCAM and CD74 RNA. Segmentation labels are used for drawing only.

```python
st,ref = AnnData(q[used]),AnnData(r[used])
st.obsm["spatial"] = a.set_index("cell_ID").loc[qids,["CenterX_local_px","CenterY_local_px"]].values
run = smk.Mapping(ref,st).prepare().solve()
pred = run.transfer(r[markers]).to_df()
print(st.shape, ref.shape)
print(pred.corrwith(q[markers],method="spearman"))
```

![EPCAM and CD74 measured and transferred onto lung tumor morphology](_static/cosmx_real-1.png)

## Show the field and the same label pixels in both rows

The composite above preserves the source channels. Overlay colors encode log counts for the selected gene. Zero is transparent. Label masks are sampled without interpolation.

CD74 appears more widespread after transfer. EPCAM preserves part of the cluster at the upper left. Neither overlay is smoothed.
