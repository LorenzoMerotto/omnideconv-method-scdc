IMAGE = lorenzomerotto/omnideconv-scdc
TAG = 0.1.0


build:
docker build -t $(IMAGE):$(TAG) --build-arg SCDC_GITHUB_REF=v$(TAG) .

run:
	mkdir -p out
	docker run --rm \
		-v $(PWD)/example_data:/data:ro \
		-v $(PWD)/out:/out \
		$(IMAGE):$(TAG) \
		run_deconvolution \
		--bulk /data/bulk.tsv \
		--single_cell_object /data/sc_counts.tsv \
		--cell_type_annotations /data/cell_annotations.tsv \
		--batch_ids /data/batch_ids.tsv \
		--output_deconvolution /out/preds.tsv


sif:
	apptainer pull omnideconv-scdc.sif docker://$(IMAGE):$(TAG)