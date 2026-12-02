import disorder
import verify_ELM_instances
import make_decoys
import run_stats


def main():
    disorder.main()
    verify_ELM_instances.main()
    make_decoys.main()
    run_stats.main()


if __name__ == '__main__':
    main()
