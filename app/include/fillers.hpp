#pragma once


namespace MicroSim::fillers{

template<typename DT>
class Constant2D
{
private:
    DT value  = 0.0;
    DT ** field = nullptr ;

public:
    Constant2D(DT _value, DT** _field) : value(_value) , field(_field) {}

    template<class hpcidclass>
    void operator()(hpcidclass id) const {
        field[id[1]][id[2]] = value ;
    }
};


template<typename DT>
class Constant1D
{
private:
    DT value  = 0.0 ;
    DT *field = nullptr ;

public:
    Constant1D(DT _value, DT** _field) : value(_value) , field(_field) {}

    template<class hpcidclass>
    void operator()(hpcidclass id) const {
        field[id[0]] = value ;
    }
};


template<typename DT>
class Circle
{
public:
    unsigned long rad = 1 ;
    unsigned long yC = 0 ;
    unsigned long xC = 0 ;

    unsigned long off = 1 ;

    DT fg = 1 ;
    DT bg = 0 ;

    DT ** field  = nullptr ;

    Circle(/* args */);
    ~Circle(){}

    template<class hpcidclass>
    void operator()(hpcidclass id) const ;

    bool condition(unsigned long y, unsigned long x) const ;

};

template <typename DT>
inline Circle<DT>::Circle()
{}

template <typename DT>
inline bool Circle<DT>::condition(unsigned long y, unsigned long x) const
{
    return (x-xC)*(x-xC) + (y-yC)*(y-yC) < rad*rad ;
}

template <typename DT>
template <class hpcidclass>
inline void Circle<DT>::operator()(hpcidclass id) const
{
    unsigned long y = id[0] + off ;
    unsigned long x = id[1] + off ;

    field[y][x] = condition(y,x) ? fg : bg ; 
}

} // end of namespace