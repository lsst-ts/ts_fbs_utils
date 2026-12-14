.. _Version_History:

===============
Version History
===============

.. towncrier release notes start

v0.20.0 (2026-12-14)
====================

New Features
------------

- Add the ``maintel/lsst_footprints.py`` module with ``get_footprints``, which builds the LSST rolling-cadence footprints, the template footprint and the ToO/microsurvey mask, and ``SURVEY_START_MJD``. The ``bandpasses`` argument restricts the footprints to a subset of bands. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- In ``maintel/lsst_ddf_presched.py``, add ``read_ddf_obs_array`` to read the pre-computed DDF observations array, and update ``generate_ddf_scheduled_obs`` to use the v5.3 default exposure times, add the dayobs and a per-dayobs index to ``scheduler_note``, and set a minimum moon distance on the observations. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- In ``maintel/lsst_surveys.py``, add cloud handling to all survey generators: ``apply_clouds_m5`` includes cloud extinction in the 5-sigma depth basis function, and ``extinction_limit`` adds a cloud mask and an ``ExtinctionLimitDetailer``. ``maintel/roman_surveys.py`` also gets ``extinction_limit``, and an ``ignore_obs`` argument. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- In ``maintel/too_surveys.py``, add a ``BandSubstituteDetailer`` to the ToO surveys that use z band, so y band (i band for SSO twilight) is used when z is not available, and add a ``for_simulation`` argument. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- In ``maintel/lsst_surveys.py``, rework ``gen_template_surveys`` to take templates in pairs (``BlobPairsSurvey``) with a per-band, declination-dependent seeing limit, a whole-sky cloud limit, fallback smaller areas and a configurable night window. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- In ``maintel/lsst_surveys.py``, update the blob, long-gaps, greedy and twilight-near-sun surveys: support unpaired bands (``band2s=None``), scale blob pair times up to ``max_pair_time``, add u and g to the greedy surveys during dark time, and include the band in the twilight-near-sun survey names. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)


Bug Fixes
---------

- The BandNexp detailer must always follow the TakeAsPairs detailer to avoid copying the wrong exposure time into non-u band visits. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- In ``maintel/lsst_surveys.py``, fix ``blob_for_long`` reusing the first band pair's ``observation_reason`` for every later band pair. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)


Documentation
-------------

- Clarify in ``maintel/basis_functions.py`` and ``maintel/surveys.py`` that the blob and DDF helpers are only used by ``MakeScheduler``, and fix the ``generate_ddf_surveys`` return annotation. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)


API Removal or Deprecation
--------------------------

- Remove the science verification (SV) surveys (``sv_config``, ``sv_ddf_presched`` and ``sv_surveys``). (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- In ``maintel/too_surveys.py``, ``gen_too_surveys`` now takes its masks through the ``masks`` argument instead of building them from ``safety_mask_params``, and the ``split_long``/``long_exp_nsnaps`` arguments are removed. The GW survey names, target names and observation reasons drop ``case`` (e.g. ``GW_case_A`` -> ``GW_A``). (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- Rename ``safety_masks`` to ``standard_masks`` in ``maintel/lsst_surveys.py``, and the ``safety_mask_params`` arguments to ``standard_mask_params`` in ``lsst_surveys``, ``roman_surveys`` and ``stability_surveys``. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- In ``maintel/lsst_surveys.py``, remove ``generate_short_blobs``, ``GOOD_SEEING_MAX`` (replaced by ``SEEING_FWHM_MAX_ZENITH_DEFAULT``), and the unused ``season*``, ``n_obs_template``, ``survey_start`` and ``max_alt`` arguments. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- Remove support for multiple snaps: the ``NEXP``/``U_NEXP`` constants and all ``nexp``/``u_nexp``/``n_snaps`` arguments in ``lsst_surveys``, ``roman_surveys`` and ``too_surveys``, and ``nsnaps`` in ``generate_ddf_scheduled_obs``. Every visit is now a single exposure. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)


Other Changes and Additions
---------------------------

- Update the ``lsst_surveys`` defaults for survey strategy v5.3: ``standard_masks`` always applies the wind mask (40 m/s) with no shadow time or time-limited shadow by default, the separate 76 degree zenith mask is removed, ``SCIENCE_PROGRAM`` is ``BLOCK-430``, and the blob survey slew and band-change estimates are updated. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- Add unit tests for ``lsst_footprints``, the new ``lsst_surveys`` behaviour and ``stability_surveys``. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)
- Require ``rubin-scheduler >=4.6.0``. (`SP-3220 <https://rubinobs.atlassian.net//browse/SP-3220>`_)


v0.19.5 (2026-09-22)
====================

Other Changes and Additions
---------------------------

- Added github workflows to check changelog creation and enforce rebasing. (`SSW-2901 <https://rubinobs.atlassian.net//browse/SSW-2901>`_)
- Updated license headers. (`SSW-2901 <https://rubinobs.atlassian.net//browse/SSW-2901>`_)
- Added support for towncrier. (`SSW-2901 <https://rubinobs.atlassian.net//browse/SSW-2901>`_)
- Updated linting rule to use tssw workflow. (`SSW-2901 <https://rubinobs.atlassian.net//browse/SSW-2901>`_)
- Updated code formatting. (`SSW-2901 <https://rubinobs.atlassian.net//browse/SSW-2901>`_)


v0.19.4
-------
* Update rubin_scheduler to v4.5.
* Use 'band' instead of 'filter' where this touches the FBS. (bandname not filtername, etc).
* Update CameraRotDitherDetailer and DitherDetailer kwargs to new 'dither' or 'per_night' versions.
* Use `MaskDirectWindBasisFunction` instead of deprecated `AvoidDirectWindBasisFunction`.
* Use `RotspUpdateDetailer` instead of deprecated `Rottep2RotspDesiredDetailer`.

v0.19.3
-------
* Add new `stability_surveys` class with `gen_az_el_rot_stability_survey` to generate a list of FieldAltAzSurveys at user provided positions. 
* Update `safety_masks` to allow user to pass None for wind_speed_maximum and skip adding AvoidDirectWind basis function.

v0.19.2
-------
* Rename gw_large to GW_case_large
* Make number of observations requested match plan (2 visits, one in g, one in i)
* Make GW_case_large too survey only return 100 visits at a time, so that HA/Alt don't get too out of sync with planned limits.
* Add feature to allow alt limits to be configurable for AuxTel surveys.

v0.19.1
-------
* Add gw_large configuration for ToO surveys, as specified 2025-11-13

v0.19.0
-------
* Modify the Roman survey configurations for fbs_config_lsst_survey to use FieldSurvey instead of DeepDrillingSurvey.
* Rename `generate_twi_blobs` to be `generate_short_blobs` to be more reflective of their actual use.
* Adds sun_alt_limit option to safety masks.

v0.18.0
-------
* Add lsst_surveys, roman_surveys, and too_surveys for use with LSST main survey configuration. The lsst_surveys are similar but not identical to the sv_surveys. Notably, kwargs for the safety_masks are now passed to all surveys in order to configure these at ts_config_scheduler. The ToO surveys are based on the 2024 workshop configurations plus updates during commissioning. The roman_surveys are temporary placeholders, but include observations for off-season RGES monitoring.

v0.17.7
-------
* Flatten `Footprint` coverage over SV survey, using ConstantFootprint instead of time-dependent footprint. Increase weight on footprint basis function.
* Add more g band visits to flatten coverage across bandpasses. This makes it more likely to get templates in all of the remaining griz bands in SV.
* Rewrite constraint on ecliptic longitude - previous constraint was written as longitude > 285 or longitude < -5, but the ecliptic longitude ranger here is 0-360 so this latter part of the constraint was doing nothing other than being confusing. Rewritten to be simply ecliptic longitude > 285 degrees. 

v0.17.6
-------
* Add minimum viable area for all kinds of pairs surveys, to avoid triggering these when there is not enough area to get a useful pairs (useful in terms of a minimum time separation, but also to avoid many filter changes).

v0.17.5
-------
* Reduce primary SV survey area from approximately 3000 sq degrees to about 750, in response to concerns about remaining time available during commissioning and current image quality, plus ability to make and use templates.

v0.17.4
-------
* Add a large `return_n_limit` value for the DDFs, which should prevent target shuffling which resulted in more filter changes.
* Add per-visit dither detailers (translational and rotational) for DDFs.

v0.17.3
-------
* Modify the default sun_alt_limit for spectroscopic and cwfs surveys to be -7 degrees.
* Add configuration option for sun_alt_limit for cwfs survey (generate_cwfs_survey). 

v0.17.2
-------
* Add a larger fiducial_FWHMEff for the M5DiffBasisFunctions. This makes it easier for SV surveys to take bluer-band visits instead of waiting for better seeing.

v0.17.1
-------
* Fix some issues with the SV configuration: observation_reason needs underscores and no spaces, and n_obs template should not be 0 for surveys that use rubin_scheduler <= 3.10.0 if they also use the NObsPerYear basis function.

v0.17.0
-------
* Add SV survey configuration support - generation of the footprint, as well as the various tiers of surveys (DDF, long-gaps (triplets), template gathering, standard pairs, twilight pairs, greedy (single) visits, and a final layer of early template gathering). This includes a DDF prescheduling generation file that more likely will long-term live in rubin_scheduler but is currently divergent from the version we have there (on purpose, to suppose "ocean" ddfs).

v0.16.1
-------

* Fix bug in MakeFieldSurveyScheduler to make targets optional.
* Update get_data_dir to allow users setting a altenative data path from an environment variable.
* Added pointing tiles for block 387.

v0.16.0
-------

* Update tools for building fieldsurvey scheduler configurations for LSSTCam
* Move the definition of fieldsurvey pointing centers to ts_config_ocs for more rapid deployment of updates

v0.15.1
-------
* Added SunAltLimitBasisFunctions to cwfs, imaging and spectroscopic surveys, to ensure that the FBS stops requesting targets beyond twilight time. The default values are -10 deg, -12 deg, and -10 deg respectively. Placing these limits lightens the load on the OSs around enabling and disabling the Scheduler near twilight.

v0.15.0
-------

* In auxtel/surveys, add an imaging survey based on a single target, with a single (larger dither) detailer.
* In auxtel/make_scheduler and utils.py - adds a type of imaging survey based on target, in addition to an imaging survey based on tiles (image_target, in addition to image_tiles). 
* In auxtel/basis_functions, remove M5Diff basis functions from imaging and spectroscopy surveys, in order to choose targets based on time when desired rather than when the best m5 is achieved.
* Adds data/auxtel_targets.yaml, to provide a list of targets for auxtel with easy configuration for individual targets.
* In auxtel/surveys, adds a function to read the auxtel_targets.yaml file.
* Extends the target.py data class to include `science_program` (aka json block) explicitly, separate from `survey_name`.

v0.14.3
-------

* In auxtel/basis_functions, override default values for shadow_minutes and pad in AltAzShadowMaskBasisFunction.
* In auxtel/surveys, pass target name as scheduler_note to field survey.

v0.14.2
-------

* Update AuxTel Tiles.
* Update github workflows to pin identify v2.6+

v0.14.1
-------

* Add candidate targets for ComCam science scheduler configurations.

v0.14.0
-------

* Update ``MakeFieldSurveyScheduler`` with ``add_field_altaz_surveys`` method, that will add ``FieldAltAzSurvey`` to the list of surveys.

v0.13.1
-------

* Add candidate targets for ComCam science scheduler configurations.

v0.13.0
-------

* Add utilities for generating ComCam science scheduler configurations.

v0.12.0
-------

* General updates to support migration to rubin-scheduler >2.

v0.11.0
-------

* Replace deprecated ``ZenithShadowMaskBasisFunction`` with ``AltAzShadowMaskBasisFunction``.

v0.10.0
-------

* Update ``auxtel/make_scheduler`` and ``auxtel/surveys`` to allow setting the cwfs survey name.

v0.9.3
------

* In ``data/auxtel_tiles.txt``, remove unused tiles and to rename AUXTEL_PHOTO_IMAGING survey to BLOCK-306.

v0.9.2
------
* In ``data/auxtel_tiles.txt``, expand photo imaging survey.
* Add bool option to toggle AvoidDirectWind basis function for AuxTel spectroscopic surveys.
* Add option to configure cwfs time gap. 

v0.9.1
------
* In ``data/auxtel_tiles.txt``, remove unused target regions.
* Update git lint workflows to call tssw common workflow. 

v0.9.0
------
* Move imports from rubin_sim to rubin_scheduler where applicable.
* Update and extend conda dependencies.

v0.8.0
------

* In ``auxtel/basis_functions.py``, add m5diff basis function to cwfs survey.
* Add MaskAzimuthBasisFucntion to maintel blob and DD surveys.
* Update maintel survey to use ``FieldSurvey`` class instead of ``DeepDrillingSurvey``.
* Add an "anytime" survey to the maintel scheduler to allow using it anytime in the day.

v0.7.3
------

* In ``data/auxtel_tiles.txt``, fixup new target regions for photo-calib survey.

v0.7.2
------

* In ``conda/meta.yaml``, update rubin_sim min_pin build and test requirements.

v0.7.1
------

* In ``data/auxtel_tiles.txt``, add target regions for photo-calib survey.
* Remove unused pytest options from ``pyproject.toml``.
* Update github workflow to skip pre-commit install.

v0.7.0
------

* Add method to configure maintel SIT survey using ``BlobSurvey`` and ``DeepDrillingSurvey``.
* Remove ``conda/conda_build_config.yaml`` file. 

v0.6.1
------

* In ``data/auxtel_tiles.txt``, update target regions for photo-calib survey.

v0.6.0
------

* In ``auxtel/basis_functions``, add second RewardNObs sequence to reward completing a region of tiles
* Update targets in to auxtel_tiles.txt data file for photo-calib survey. 


v0.5.1
------

* In ``auxtel/basis_functions``, remove balanceVisists from spec survey and update unit test. 
* Add pre_commit_config file. 
* Add new targets to auxtel_tiles.txt data file for photo-calib survey. 

v0.5.0
------

* Add option to pass list of detailers to spec and image surveys.
* Update git workflow to run ``pre-commit`` check using ``ts-pre-commit-config``.
* Run ``black`` and ``isort`` in the entire package.
* Update ``.gitignore`` with new ``ts-pre-commit-config``.
* Add sub-module to configure maintel for star tracker survey using ``FieldSurvey``.
* In ``auxtel/basis_functions``, fix typos in docstrings.
* In ``utils``, add new method to read maintel tiles.
* Add tiles for Main Telescope surveys.

v0.4.1
------

* Add target field to auxtel_tiles.txt data file.
* Edit version history to match tag-released version history.  
* Update .github/workflows/lint.yaml python version to 3.10

v0.4.0
------

* Update rubin_sim dependencies to be consistent with v1.0+.
* Update conda build.

v0.3.1
------

* Update zenith_shadow_mask basis function min_alt for all surveys.

v0.3.0
------

* Add optional filter_list keyword to VisitGap imaging survey.
* Update conda build recipe.
* In ```test_basis_functions.py``` update unit tests with filter_list keyword.

v0.2.1
------

* Reduce auxtel imaging survey target fields.

v0.2.0
------

* Add optional moon_distance attribute to target class.
* Add BalanceVisits basis function to spectroscopic survey class.

v0.1.1
------

* Fix text encoding in some targets in auxtel_tiles data file.
* Add support for building conda packages with both python 3.8 and 3.10.

v0.1.0
------

* Initial version of Feature Based Scheduler Utility package focused on AuxTel.
