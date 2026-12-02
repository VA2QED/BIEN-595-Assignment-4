import disorder
import verify_ELM_instances
import make_decoys
import run_stats
import disease_overlap
import case_studies
import make_figures


def main():
    disorder.main()
    verify_ELM_instances.main()
    make_decoys.main()
    run_stats.main()
    disease_overlap.main()
    case_studies.main()
    make_figures.main()


if __name__ == '__main__':
    main()
