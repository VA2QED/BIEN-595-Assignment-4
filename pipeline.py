import download
import disorder
import verify_ELM_instances
import gnomAD_api
import make_decoys
import run_stats


def main():
    download.main()
    disorder.main()
    verify_ELM_instances.main()
    gnomAD_api.main()
    make_decoys.main()
    run_stats.main()


if __name__ == '__main__':
    main()
