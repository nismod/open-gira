"""
Publish open-gira outputs for visualisation (WP12).

Registers configured outputs from an existing results directory as an
irv-datapkg results run (``{catalogue_dir}/{run}/``: STAC catalogue, one
collection per layer, GeoParquet 1.1 files), then syncs it to
``{remote}/{run}`` = ``{BASE}/results/open-gira/{run}`` with irv-datapkg's
publish. Nothing is recomputed: the rules declare no inputs, so they never
trigger upstream jobs, and run whenever asked for by name:

    snakemake -c1 results_catalogue        # build/confirm the local run catalogue
    snakemake -c1 results_publish          # ... and publish (dry run by default)
    snakemake -c1 results_publish --config 'publish_results={"dry_run": false}'

Disabled unless ``publish_results.enabled`` is true. See
docs/src/user-guide/usage/publish-results.md and irv-datapkg
docs/catalogue-spec.md section 8.
"""

from open_gira.results import ResultsPublisher, write_report

RESULTS_PUBLISHER = ResultsPublisher(config, repo=os.path.dirname(workflow.basedir))
RESULTS_PUBLISHER.check()

if RESULTS_PUBLISHER.enabled:

    rule results_catalogue:
        """
        Write (or confirm, if unchanged) the local results run catalogue from
        the outputs found under publish_results.results_dir.
        """
        localrule: True
        run:
            root = RESULTS_PUBLISHER.build()
            print(f"results run catalogue: {root}")

    rule results_publish:
        """
        Build the run catalogue, then publish it to publish_results.remote
        (dry run unless publish_results.dry_run is false) and write a report
        to {catalogue_dir}/reports/publish-{run}.json.
        """
        localrule: True
        run:
            root = RESULTS_PUBLISHER.build()
            report = RESULTS_PUBLISHER.publish(root)
            path = RESULTS_PUBLISHER.catalogue_dir / "reports" / f"publish-{report['run']}.json"
            print(f"publish report: {write_report(report, path)}")
