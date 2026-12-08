// Minimal LCIO dump/validation tool: reads every event sequentially, optionally
// only a subset of collections, prints collection summary for the first event
// and reports the exact exception text on failure.
// Usage: lcio_dump file.slcio [nmax] [col1 col2 ...]
#include <IO/LCReader.h>
#include <IOIMPL/LCFactory.h>
#include <EVENT/LCCollection.h>
#include <EVENT/LCEvent.h>
#include <exception>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

int main(int argc, char** argv) {
  if (argc < 2) { std::cerr << "usage: lcio_dump file.slcio [nmax] [cols...]\n"; return 1; }
  long nmax = argc > 2 ? std::stol(argv[2]) : -1;
  std::vector<std::string> cols(argv + std::min(argc, 3), argv + argc);
  std::unique_ptr<IO::LCReader> rd(IOIMPL::LCFactory::getInstance()->createLCReader());
  if (!cols.empty()) rd->setReadCollectionNames(cols);
  rd->open(argv[1]);
  long n = 0;
  try {
    while (EVENT::LCEvent* evt = rd->readNextEvent()) {
      if (n == 0) {
        std::cout << "run " << evt->getRunNumber() << " event " << evt->getEventNumber()
                  << " detector " << evt->getDetectorName() << "\n";
        for (auto& name : *evt->getCollectionNames()) {
          auto* c = evt->getCollection(name);
          std::cout << "  " << name << "  " << c->getTypeName() << "  " << c->getNumberOfElements() << "\n";
        }
      }
      if (++n == nmax) break;
    }
  } catch (std::exception& e) {
    std::cerr << "EXCEPTION after " << n << " events: " << e.what() << "\n";
    return 2;
  }
  std::cout << "events read: " << n << "\n";
  return 0;
}
