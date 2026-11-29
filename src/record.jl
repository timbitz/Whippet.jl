
mutable struct FASTQRecord
   sequence::BioSequence{DNAAlphabet{2}}
   quality::Vector{UInt8}
   raw::FASTQ.Record

   FASTQRecord() = new( BioSequence{DNAAlphabet{2}}(),
                        Vector{UInt8}(), FASTQ.Record() )
end

Base.read!( parser::FASTQ.Reader, rec::FASTQRecord ) = read!( parser, rec.raw )

const _DNA2_SANITIZE = let tbl = fill(UInt8('A'), 256)
   for (c, v) in (('A','A'), ('a','A'), ('C','C'), ('c','C'),
                  ('G','G'), ('g','G'), ('T','T'), ('t','T'))
      tbl[Int(UInt8(c)) + 1] = UInt8(v)
   end
   tbl
end

function Base.fill!( rec::FASTQRecord, offset=33 )
   data = rec.raw.data
   sfirst = first(rec.raw.sequence)
   slast = last(rec.raw.sequence)
   @inbounds for i in sfirst:slast
      data[i] = _DNA2_SANITIZE[Int(data[i]) + 1]
   end
   rec.sequence = BioSequences.BioSequence{BioSequences.DNAAlphabet{2}}( data,
                                                                         sfirst,
                                                                         slast )
   rec.quality  = data[rec.raw.quality] .- convert(UInt8, offset)
   rec
end

Base.string( rec::FASTQRecord ) = String(rec.raw.data[rec.raw.identifier])

function reverse_complement!(rec::FASTQRecord)
   BioSequences.reverse_complement!(rec.sequence)
   reverse!(rec.quality)
end
