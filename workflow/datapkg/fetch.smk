"""
Fetch inputs from the irv-datapkg catalogue (WP10 stage A).

For every dataset enabled under ``config["datapkg"]["sources"]`` this module
defines one rule per mapped output, ``datapkg_{dataset}_{key}``, writing
``{OUTPUT_DIR}/{path}`` -- the same path the legacy ``download_*`` rule writes.
A ``ruleorder`` puts each generated rule ahead of the download rule it
``replaces``, so downstream rules (and ``rules.download_*.output`` references)
are unchanged. Disabled datasets define no rules: the download rules apply.

Hazard rasters (``hazard_datasets``) are served from inside the
``download_hazard_datasets`` checkpoint (flood/aqueduct.smk), using the same
helper, because downstream rules depend on that checkpoint by name.

With ``datapkg.lock_file`` set, fetches go through the lock file
(``Catalog.from_lock`` / ``fetch_locked``): pinned versions and sha256
checksums, with no STAC reads where the lock records what a source selects.
Rule ``datapkg_lock`` creates the lock from ``base`` + ``release`` if it is
absent, locking only the items the enabled sources use. Parse time checks the
lock file cheaply (no catalogue reads); run ``snakemake -c1 datapkg_check_lock``
to compare it with the catalogue (``Catalog.lock_matches``).

See docs/src/user-guide/usage/datapkg-inputs.md.
"""

from open_gira.datapkg import Datapkg, DatapkgConfigError, LOCK_RULE

DATAPKG = Datapkg(config)
DATAPKG.check()

if DATAPKG.active and DATAPKG.lock_file:

    rule datapkg_lock:
        """
        Pin the enabled irv-datapkg datasets: versions and asset checksums.
        Commit the result; delete it to re-lock.
        """
        output:
            lock=DATAPKG.lock_file,
        run:
            DATAPKG.write_lock(output.lock)

    rule datapkg_check_lock:
        """
        Compare the lock file with the catalogue release (versions, retirement,
        checksums of the selected items). Run by name:
        snakemake -c1 datapkg_check_lock
        """
        localrule: True
        input:
            lock=DATAPKG.lock_file,
        run:
            diff = DATAPKG.verify_lock()
            if not diff:
                raise DatapkgConfigError(
                    f"{input.lock} does not match the catalogue: {diff}. Delete it "
                    f"and run `snakemake -c1 -- {input.lock}` to re-lock."
                )
            print(f"{input.lock}: {diff}")


for _out in DATAPKG.file_outputs():

    rule:
        name:
            _out.rule_name
        input:
            lock=DATAPKG.lock_inputs(),
        output:
            "{OUTPUT_DIR}/" + _out.path,
        wildcard_constraints:
            **_out.wildcard_constraints,
        params:
            # pass loop values via params: run blocks bind late
            dataset=_out.dataset,
            spec=_out.spec,
        run:
            DATAPKG.fetch_file(params.dataset, params.spec, output[0], dict(wildcards))

    for _replaced in _out.replaces:
        workflow.ruleorder(_out.rule_name, _replaced)


"""
Test with (after enabling e.g. datapkg.sources.wri_powerplants):
snakemake -c1 -- results/input/powerplants/global_power_plant_database.csv
"""
