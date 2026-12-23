# Changelog

## 1.0.0 (2026-12-23)


### Features

* add circos plot of novel insertions and plot of inherited insertions ([78d0584](https://github.com/niekwit/PARTRIDGE/commit/78d0584be892f85eedfe5866a259ca43b7679edc))
* add novel insertion flagging, full RepeatMasker BED and bwa-mem2 -Y ([3d12565](https://github.com/niekwit/PARTRIDGE/commit/3d125654002d5247da03b851de1776c75654fa02))
* add rules sheet to flagged_insertions.xlsx ([f636935](https://github.com/niekwit/PARTRIDGE/commit/f636935852f3bacc348b221e863d37a592ed8191))
* annotate sites on non-reference strain segments in flagged_insertions.xlsx ([c86d91d](https://github.com/niekwit/PARTRIDGE/commit/c86d91db19c5f2011e9f6001f313b86ea341c755))
* classify insertion sites as inherited, germline or somatic using a pedigree ([3310b71](https://github.com/niekwit/PARTRIDGE/commit/3310b71a14da773fe73814149fe8145498609a99))
* classify sites as inherited, germline or somatic with a pedigree ([a35fad8](https://github.com/niekwit/PARTRIDGE/commit/a35fad8104b49af15b89e37665691edf0eba6c11))
* colour VAF points by genotype, shape by source match ([af4ddd6](https://github.com/niekwit/PARTRIDGE/commit/af4ddd678fe84fa7f83e2b490b142aa61279fe69))
* config option to leave strain-segment sites out of the circos plot ([5247371](https://github.com/niekwit/PARTRIDGE/commit/5247371e80bc8578c8fd2d5b78e44dc73c36f978))
* detect non-reference strain segments behind clusters of single-mouse sites ([798809a](https://github.com/niekwit/PARTRIDGE/commit/798809aae99352228129c75012dc0e1294cb1919))
* estimate insertion VAF in the workflow, with inherited sites as control ([c4968d0](https://github.com/niekwit/PARTRIDGE/commit/c4968d00efe5e1ffd788e64f98496a5731dccd10))
* estimate insertion VAF in the workflow, with inherited sites as control ([026e5ed](https://github.com/niekwit/PARTRIDGE/commit/026e5ed1fc5897e189a5a659237cbafdac341085))
* let rule 3 tolerate up to 10% discordant clips ([4df682f](https://github.com/niekwit/PARTRIDGE/commit/4df682fec5c6b60a646b8cca15bd788935f24702))
* link each novel site to its source element in the circos plots ([97df050](https://github.com/niekwit/PARTRIDGE/commit/97df05004fc5f3a4040c001820840e269c95feff))
* make the strain-segment annotation rule 6 and apply it in the circos plot ([f7c45a9](https://github.com/niekwit/PARTRIDGE/commit/f7c45a958c77b5da2e92dae45797f4a89b96c8b7))
* mark dense clusters of single-mouse sites as strain segments ([66318aa](https://github.com/niekwit/PARTRIDGE/commit/66318aad4a195332d029b247cc7986b404ed3cb9))
* mark VAF carriers and source match ([6d592f8](https://github.com/niekwit/PARTRIDGE/commit/6d592f8eab9dcc199289f784973b2624489fb201))
* mark VAF carriers and source match ([08a4817](https://github.com/niekwit/PARTRIDGE/commit/08a4817f49c8a3f1686ad63642d25860200711ee))
* optional local reference files and SNP chromosome list ([60d90c6](https://github.com/niekwit/PARTRIDGE/commit/60d90c60ce7aceb01ff2269441521bb4ab0f1895))
* plot insertion VAF by group (somatic, strain segment, inherited) ([095c3f0](https://github.com/niekwit/PARTRIDGE/commit/095c3f0f2068176154545cc6bd6eceaeee66ae31))
* record source scores and ties; explain the source selection ([7f13837](https://github.com/niekwit/PARTRIDGE/commit/7f138370217ba7de5c8e2efbc1259bd8e554492c))
* source links, source ties and rule 6 in the circos plots ([10ac78d](https://github.com/niekwit/PARTRIDGE/commit/10ac78d234fa31873b4c3d361146c22d04296a67))


### Bug Fixes

* address CodeRabbit review of the circos source links ([a5684ce](https://github.com/niekwit/PARTRIDGE/commit/a5684ce6f154c95aa5d261a27327acb30682dc75))
* address CodeRabbit review of the VAF carriers and source match ([5dcb6fc](https://github.com/niekwit/PARTRIDGE/commit/5dcb6fcd42e12ba149427b33aa796bb471fb110a))
* address CodeRabbit review of the VAF step ([aa5afff](https://github.com/niekwit/PARTRIDGE/commit/aa5afffcff2b10b9c56adfc5872354ed21995e60))
* address the review of the inheritance classification ([81be149](https://github.com/niekwit/PARTRIDGE/commit/81be149a331cdc362ef08433700ed83c791ed3fb))
* count every sample with a site towards n_mice, not only uniquely mapped ones ([a975eed](https://github.com/niekwit/PARTRIDGE/commit/a975eed6d7197f5fe10e2cc363605e8b4bcd28ce))
* declare the HMM file as input of extract_insertions ([6aed16a](https://github.com/niekwit/PARTRIDGE/commit/6aed16a23373df68248b5230c6d8b1e790e09e26))
* do not count samples without a VAF as non-carriers ([8c87f17](https://github.com/niekwit/PARTRIDGE/commit/8c87f175be7673cb44aa82167644d02a6fd57f63))
* handle empty input in flag_novel_insertions.py and plot_snp_blocks.R ([c94f607](https://github.com/niekwit/PARTRIDGE/commit/c94f607163c5e8a37046d297c9ab45457760b6a7))
* kinship pairs from the sample sheet; parents named without a row ([00215bc](https://github.com/niekwit/PARTRIDGE/commit/00215bc8a9f643eb0a976156a7f933d2ade60797))
* no blank caption line without source data; document plot colours ([1654774](https://github.com/niekwit/PARTRIDGE/commit/1654774b23cad83b50a60fb86e2390eab84860a2))
* no duplicate "Unknown" genotype colour ([1865137](https://github.com/niekwit/PARTRIDGE/commit/1865137f84b4d8d6be7e8abc981dc56d32013035))
* show boolean columns as TRUE/FALSE in flagged_insertions.xlsx ([fbb7c20](https://github.com/niekwit/PARTRIDGE/commit/fbb7c2058a8d3b698fae2f3823d4816566009c82))
* stop one insertion being split into several sites ([396817e](https://github.com/niekwit/PARTRIDGE/commit/396817e7b45f03a0c5f7fb42b5add3c4818f6719))
* use the real TSD end in collect_evidence.py headers ([7284c04](https://github.com/niekwit/PARTRIDGE/commit/7284c0427fa75582241a94dff5954b6500f540bb))
* use the source pair's identity and keep strands apart ([7f78501](https://github.com/niekwit/PARTRIDGE/commit/7f78501672dd34b077904d3c9d90c52f785ccc71))


### Performance Improvements

* count source coverage in parallel processes ([051867d](https://github.com/niekwit/PARTRIDGE/commit/051867d7efdb5ec6611611b99bad7a07ef78489b))
* process BAMs in parallel in ervk_enrichment_qc.py ([bfe775a](https://github.com/niekwit/PARTRIDGE/commit/bfe775a97ccb7fecff86e6f19391221d2388633f))

## [1.3.0](https://github.com/snakemake-workflows/snakemake-workflow-template/compare/v1.2.0...v1.3.0) (2026-03-27)


### Features

* various changes to accomodate new wf catalog features ([7842e34](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/7842e34fccfe36e9aae766e6ce1892f6ee2c6155))


### Bug Fixes

* license year, new rules ordering with snakefmt, wrapper updates ([20958fb](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/20958fbf218257e68207c18ba28798ba6a9cd5ce))
* update github CI workflows ([5835ce7](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/5835ce7580e7c8a0b98f46f27d41094c692d9677))
* updated schema so all wf params are rendered in catalog ([dbadc80](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/dbadc80556dbc69cca53fd576067efe6a52ec89c))

## [1.2.0](https://github.com/snakemake-workflows/snakemake-workflow-template/compare/v1.1.0...v1.2.0) (2026-01-20)


### Features

* add profile info ([a42db58](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/a42db586610df85a78995c1fc9503553b2fab1ce))
* added profiles directory with a README.txt ([d0a8ea2](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/d0a8ea26f321fb8d3b2f0825e4a34b3d8c92948a))
* included information to the profiles directory ([a1b6b49](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/a1b6b495aaeb340a990f52a2d4d3e5440e2f6a67))


### Bug Fixes

* added missing content section ([014867f](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/014867f449ec6c00cad16850a827ef0df026eb50))
* move schemas folder from `config/` to `workflow/` ([605c11e](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/605c11e447b1de66eb9284e8df18a66f4273f079))
* move schemas folder from `config/` to `workflow/` ([a0d2f03](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/a0d2f03ac2888f77248f00068dbdd46c028d747a))
* switch from `samplesheet` to `sample_sheet`, as this is not a compound word ([8da47d7](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/8da47d771a48159ee05480ccb73937faf0a02279))
* switch from `samplesheet` to `sample_sheet`, as this is not a compound word ([d7e4ab3](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/d7e4ab351b3513a182847bf76bacc1addfa90641))

## [1.1.0](https://github.com/snakemake-workflows/snakemake-workflow-template/compare/v1.0.0...v1.1.0) (2025-07-29)


### Features

* complete minimal workflow as template ([2348055](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/234805535a6353a3db59d5bba0a4b38fe8194d97))
* complete, reproducible example workflow ([1dfa7ad](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/1dfa7adb0120880ae5e85c57551d5e698a057497))
* larger update to feature fully-functional example and github actions ([93c08fc](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/93c08fc9db2f8619af7b90784db83d18ed656f25))
* major simplification of rules, replacement of others by wrappers ([3811ef7](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/3811ef796df4fe38fb7161f9a1b06fac9db86d5b))
* major simplification of template and update docs ([81ee089](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/81ee08989857366893593a333615523f05295f87))
* replaced get genome script with simple shell command ([9208995](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/9208995b78433ce3680a0b0e453ddcf5915abcef))
* update github actions workflow in linting part ([27d53ee](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/27d53eecfad935f50bc62a30248141891a4329ee))
* update github actions workflow. check formatting of yaml files using prettier ([9f5131b](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/9f5131bf0eeaf1eb7fb0937b2840f73db2a02724))
* updated all GH actions to latest versions ([4d7b3a2](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/4d7b3a2b143c304b6dcf487664c392c4a5e98f74))
* updated github actions workflow ([fd36648](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/fd3664841b830ae670549aabb214eb6004aa696d))
* updated github actions workflow ([7a3a40e](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/7a3a40e62df01b37a802a085e7210014eb3fba82))


### Bug Fixes

* 2nd attempt to fix release please wf ([f81847f](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/f81847fdfd39d99e795006da4f84701ee6ba8ddc))
* added usage docs ([776b97e](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/776b97e3d0e928d98f4c48e619090b47f702dcab))
* all-temp needs explicit input of multiqc zip dirs ([026c35a](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/026c35aebfb140746bc823ce06327e25c9a40cf1))
* change release type to 'go', fixes release please wf ([658c784](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/658c784ab5d70b117ce9dd386f5b07f8e4ff782d))
* change release type to 'go', fixes release please wf ([a81ab9d](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/a81ab9def05667e23c5e59ac881c7a57b9f1b767))
* code review issues ([97faf1a](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/97faf1ae8bde189094e6b46568f3911f01b625fd))
* dont remove temp files for test runs ([0c2c8d1](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/0c2c8d19c51648872d09a8f697826b9445bafc81))
* formatting, logging ([d6c819e](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/d6c819efcadde1ad4af342152d3aef2a982983d0))
* lint error and docs update ([cf59f11](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/cf59f11acc11c01866ad56971fd132661f4f32be))
* recommended `.yaml` file extension, latest schema version ([e649e12](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/e649e12be9c447e8c366847ddf3531e216306c97))
* release please workflow requires additional permission ([0993271](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/0993271f0077e5a548755679b2b8952d18795580))
* release please workflow requires additional permission ([3651295](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/36512953f851611f18676a4f18e6e5684932ef61))
* removed unused templates, update catalog yml ([b5c292f](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/b5c292ff4b476441d8068ca8013e3b931d30fc04))
* revert to GitHub Actions status badge requiring `owner` and `repo` set by user ([dd163f3](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/dd163f33a5299ecbeb10eb019ef5e8c727f0422a))
* snakefmt error ([70d670a](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/70d670a91c79c0a9d89c59fff6add3f1036753a3))
* update release-please GH workflow ([1dad25d](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/1dad25da5de222982b0cdf35a91be6ecc5a81a42))
* update release-please GH workflow ([0ea4df2](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/0ea4df2f746e0fc760c06a3b902e2ee8bdf2ff42))
* update snakemake action ([fac8662](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/fac8662193fa501fdfc2f3bb94e7549b96dec500))
* updated schemas and params docs ([facf377](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/facf377a7cc107b3e8db0793b21027a9f3df0eeb))
* updates to enable release-please action again ([8d9552b](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/8d9552b8369ca6b115ee00777f45cf641312dde3))
* use recommended `.yaml` file extension (https://www.yaml.info/learn/bestpractices.html#file) ([dc3dc1a](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/dc3dc1aa798a009644f938ef41df02f370e09466))
* various changes to formatting and example rules ([b9b2366](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/b9b236645ad961cd7a8886c1697b27f3694ee047))

## 1.0.0 (2025-05-07)


### Features

* complete minimal workflow as template ([2348055](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/234805535a6353a3db59d5bba0a4b38fe8194d97))
* complete, reproducible example workflow ([1dfa7ad](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/1dfa7adb0120880ae5e85c57551d5e698a057497))
* larger update to feature fully-functional example and github actions ([93c08fc](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/93c08fc9db2f8619af7b90784db83d18ed656f25))
* major simplification of rules, replacement of others by wrappers ([3811ef7](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/3811ef796df4fe38fb7161f9a1b06fac9db86d5b))
* major simplification of template and update docs ([81ee089](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/81ee08989857366893593a333615523f05295f87))
* replaced get genome script with simple shell command ([9208995](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/9208995b78433ce3680a0b0e453ddcf5915abcef))
* update github actions workflow in linting part ([27d53ee](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/27d53eecfad935f50bc62a30248141891a4329ee))
* update github actions workflow. check formatting of yaml files using prettier ([9f5131b](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/9f5131bf0eeaf1eb7fb0937b2840f73db2a02724))
* updated all GH actions to latest versions ([4d7b3a2](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/4d7b3a2b143c304b6dcf487664c392c4a5e98f74))
* updated github actions workflow ([fd36648](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/fd3664841b830ae670549aabb214eb6004aa696d))
* updated github actions workflow ([7a3a40e](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/7a3a40e62df01b37a802a085e7210014eb3fba82))


### Bug Fixes

* 2nd attempt to fix release please wf ([f81847f](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/f81847fdfd39d99e795006da4f84701ee6ba8ddc))
* added usage docs ([776b97e](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/776b97e3d0e928d98f4c48e619090b47f702dcab))
* all-temp needs explicit input of multiqc zip dirs ([026c35a](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/026c35aebfb140746bc823ce06327e25c9a40cf1))
* change release type to 'go', fixes release please wf ([658c784](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/658c784ab5d70b117ce9dd386f5b07f8e4ff782d))
* change release type to 'go', fixes release please wf ([a81ab9d](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/a81ab9def05667e23c5e59ac881c7a57b9f1b767))
* code review issues ([97faf1a](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/97faf1ae8bde189094e6b46568f3911f01b625fd))
* dont remove temp files for test runs ([0c2c8d1](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/0c2c8d19c51648872d09a8f697826b9445bafc81))
* formatting, logging ([d6c819e](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/d6c819efcadde1ad4af342152d3aef2a982983d0))
* lint error and docs update ([cf59f11](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/cf59f11acc11c01866ad56971fd132661f4f32be))
* removed unused templates, update catalog yml ([b5c292f](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/b5c292ff4b476441d8068ca8013e3b931d30fc04))
* snakefmt error ([70d670a](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/70d670a91c79c0a9d89c59fff6add3f1036753a3))
* update release-please GH workflow ([1dad25d](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/1dad25da5de222982b0cdf35a91be6ecc5a81a42))
* update release-please GH workflow ([0ea4df2](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/0ea4df2f746e0fc760c06a3b902e2ee8bdf2ff42))
* update snakemake action ([fac8662](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/fac8662193fa501fdfc2f3bb94e7549b96dec500))
* updated schemas and params docs ([facf377](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/facf377a7cc107b3e8db0793b21027a9f3df0eeb))
* updates to enable release-please action again ([8d9552b](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/8d9552b8369ca6b115ee00777f45cf641312dde3))
* various changes to formatting and example rules ([b9b2366](https://github.com/snakemake-workflows/snakemake-workflow-template/commit/b9b236645ad961cd7a8886c1697b27f3694ee047))
